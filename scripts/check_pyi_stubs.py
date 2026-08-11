#!/usr/bin/env python3
"""Check that ``rustree.pyi`` still matches the compiled ``rustree`` module.

``rustree.pyi`` is hand-maintained, so it drifts silently whenever a
``#[pyfunction]`` / ``#[pyclass]`` / ``#[pymethods]`` item is added, renamed or
removed on the Rust side.  This script imports the *built* extension module,
enumerates its public API with ``dir()``/``inspect``, parses the stub with
``ast``, and diffs the two sets.

Failures (exit status 1) are reported in two directions:

* ``missing from stub``  -- exists at runtime, not declared in the stub.  Type
  checkers will reject correct user code.
* ``stub only``          -- declared in the stub, absent at runtime.  Type
  checkers will accept code that raises ``AttributeError``.

Usage::

    python scripts/check_pyi_stubs.py                 # both directions, fails on either
    python scripts/check_pyi_stubs.py --stub path.pyi
    python scripts/check_pyi_stubs.py --no-stub-only  # only report runtime->stub gaps

Requires the module to be importable (``maturin build --features python`` +
``pip install`` the wheel, or ``maturin develop``).
"""

from __future__ import annotations

import argparse
import ast
import importlib
import inspect
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Known, accepted discrepancies.
#
# Every entry here is a real inconsistency that this script would otherwise
# flag; it is allow-listed only because fixing it means touching code owned
# elsewhere.  Keep the list short and always explain *why*.
# ---------------------------------------------------------------------------

# Declared in rustree.pyi but never registered with `m.add_class::<..>()` in
# src/python/mod.rs, so `rustree.PyInducedTransfer` does not exist at runtime.
# Instances *are* returned by PyGeneTree methods, so the stub is useful, but
# either the class should be registered or the stub entry dropped.
KNOWN_STUB_ONLY_CLASSES = {"PyInducedTransfer"}

# Module-level *type aliases* declared in the stub purely so its own annotations
# can refer to them.  They are a static-typing construct with no counterpart in
# the compiled module, so the stub-only direction must not flag them: there is
# nothing for the Rust side to add.  This is not drift and needs no follow-up.
STUB_TYPE_ALIASES = {"RateArg"}

# Drift that already existed when this check was introduced.  rustree.pyi is
# owned by another workstream, so these are recorded rather than fixed here:
# each one is a real method on the compiled class that the stub never declares,
# and each entry should be deleted from this set once the stub catches up.
KNOWN_MISSING_FROM_STUB = {
    "PyGeneTree.find_node_index",
    "PySpeciesTree.find_node_index",
    "PySpeciesTree.robinson_foulds",
    "PySpeciesTree.unrooted_robinson_foulds",
}

# Dunders worth diffing: they change how a type checker treats the object.
# Everything else (__new__/__init__/__repr__/...) exists on every pyo3 class
# whether or not #[new] was declared, so requiring it in the stub is noise.
CHECKED_DUNDERS = {
    "__iter__",
    "__next__",
    "__len__",
    "__getitem__",
    "__setitem__",
    "__contains__",
    "__call__",
    "__enter__",
    "__exit__",
}

# Attributes every extension module/class carries; never declared in stubs.
MODULE_DUNDER_SKIP = {
    "__all__",
    "__builtins__",
    "__doc__",
    "__file__",
    "__loader__",
    "__name__",
    "__package__",
    "__path__",
    "__spec__",
    "__test__",
    "__version__",
}

CLASS_ATTR_SKIP = {
    "__dict__",
    "__doc__",
    "__module__",
    "__weakref__",
    "__qualname__",
    "__firstlineno__",
    "__static_attributes__",
    "__annotations__",
    "__dictoffset__",
    "__basicsize__",
    "__flags__",
}

# pyo3 exposes construction through ``__new__``; stubs conventionally write
# ``__init__``.  Treat either spelling as satisfying the other.
CONSTRUCTOR_ALIASES = {"__new__", "__init__"}


# ---------------------------------------------------------------------------
# Runtime side
# ---------------------------------------------------------------------------


def runtime_api(module_name: str) -> tuple[dict[str, set[str]], set[str]]:
    """Return ({class name: member names}, {module-level function names})."""
    module = importlib.import_module(module_name)
    classes: dict[str, set[str]] = {}
    functions: set[str] = set()

    for name in dir(module):
        if name in MODULE_DUNDER_SKIP:
            continue
        obj = getattr(module, name)
        if inspect.ismodule(obj):
            # maturin's package wrapper re-exports the inner extension module
            # under its own name; stubs never declare it.
            continue
        if inspect.isclass(obj):
            classes[name] = class_members(obj)
        elif inspect.isroutine(obj):
            functions.add(name)
        elif name.startswith("__"):
            continue
        else:
            # Module-level constants: treat like a declared name.
            functions.add(name)

    return classes, functions


def class_members(cls: type) -> set[str]:
    """Public members a pyo3 class declares itself (methods, getters, slots)."""
    members: set[str] = set()
    for name in vars(cls):
        if name in CLASS_ATTR_SKIP:
            continue
        if name in CONSTRUCTOR_ALIASES:
            members.add("__init__")
            continue
        members.add(name)
    return members


# ---------------------------------------------------------------------------
# Stub side
# ---------------------------------------------------------------------------


def stub_api(stub_path: Path) -> tuple[dict[str, set[str]], set[str]]:
    tree = ast.parse(stub_path.read_text(), filename=str(stub_path))
    classes: dict[str, set[str]] = {}
    names: set[str] = set()

    for node in tree.body:
        if isinstance(node, ast.ClassDef):
            classes[node.name] = stub_class_members(node)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            names.add(node.name)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names.add(node.target.id)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    names.add(target.id)

    return classes, names


def stub_class_members(node: ast.ClassDef) -> set[str]:
    members: set[str] = set()
    for item in node.body:
        if isinstance(item, (ast.FunctionDef, ast.AsyncFunctionDef)):
            members.add("__init__" if item.name in CONSTRUCTOR_ALIASES else item.name)
        elif isinstance(item, ast.AnnAssign) and isinstance(item.target, ast.Name):
            members.add(item.target.id)
        elif isinstance(item, ast.Assign):
            for target in item.targets:
                if isinstance(target, ast.Name):
                    members.add(target.id)
    return members


# ---------------------------------------------------------------------------
# Diff
# ---------------------------------------------------------------------------


def main() -> int:
    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--module", default="rustree", help="module to introspect")
    parser.add_argument(
        "--stub",
        type=Path,
        default=repo_root / "rustree.pyi",
        help="path to the .pyi stub",
    )
    parser.add_argument(
        "--no-stub-only",
        action="store_true",
        help="do not fail on names declared in the stub but absent at runtime",
    )
    args = parser.parse_args()

    if not args.stub.is_file():
        print(f"ERROR: stub not found: {args.stub}", file=sys.stderr)
        return 2

    try:
        runtime_classes, runtime_names = runtime_api(args.module)
    except ImportError as exc:  # pragma: no cover - environment problem
        print(f"ERROR: cannot import {args.module!r}: {exc}", file=sys.stderr)
        print("Build it first: maturin build --features python", file=sys.stderr)
        return 2

    stub_classes, stub_names = stub_api(args.stub)

    missing: list[str] = []
    stub_only: list[str] = []

    for name in sorted(runtime_names):
        if name not in stub_names and name not in stub_classes:
            missing.append(f"function/constant {name!r} missing from stub")

    satisfied_allowlist: list[str] = []
    for cls_name in sorted(runtime_classes):
        if cls_name not in stub_classes:
            missing.append(f"class {cls_name!r} missing from stub")
            continue
        declared = stub_classes[cls_name]
        for member in sorted(runtime_classes[cls_name]):
            if member.startswith("__") and member not in CHECKED_DUNDERS:
                continue
            qualified = f"{cls_name}.{member}"
            if member in declared:
                if qualified in KNOWN_MISSING_FROM_STUB:
                    satisfied_allowlist.append(qualified)
                continue
            if qualified in KNOWN_MISSING_FROM_STUB:
                continue
            missing.append(f"{qualified} missing from stub")

    for name in sorted(stub_names):
        if name in STUB_TYPE_ALIASES:
            continue
        if name not in runtime_names and name not in runtime_classes:
            stub_only.append(f"function/constant {name!r} declared in stub only")

    for cls_name in sorted(stub_classes):
        if cls_name in KNOWN_STUB_ONLY_CLASSES:
            continue
        if cls_name not in runtime_classes:
            stub_only.append(f"class {cls_name!r} declared in stub only")
            continue
        available = runtime_classes[cls_name]
        for member in sorted(stub_classes[cls_name]):
            if member not in available:
                stub_only.append(f"{cls_name}.{member} declared in stub only")

    print(
        f"Checked {len(runtime_classes)} classes and {len(runtime_names)} "
        f"module-level names of {args.module!r} against {args.stub.name}"
    )

    if missing:
        print(f"\n{len(missing)} item(s) missing from the stub:")
        for line in missing:
            print(f"  - {line}")

    if stub_only:
        label = "warning" if args.no_stub_only else "error"
        print(f"\n{len(stub_only)} item(s) in the stub only ({label}):")
        for line in stub_only:
            print(f"  - {line}")

    allow_listed = sorted(KNOWN_STUB_ONLY_CLASSES | KNOWN_MISSING_FROM_STUB)
    if allow_listed:
        print("\nAllow-listed known drift (tracked, not enforced):")
        for line in allow_listed:
            print(f"  - {line}")

    if satisfied_allowlist:
        print(
            "\nNOTE: these allow-list entries are now declared in the stub; "
            "delete them from KNOWN_MISSING_FROM_STUB in this script:"
        )
        for line in sorted(satisfied_allowlist):
            print(f"  - {line}")

    failed = bool(missing) or (bool(stub_only) and not args.no_stub_only)
    if failed:
        print("\nrustree.pyi is out of sync with the compiled module.")
        return 1

    print("\nrustree.pyi matches the compiled module.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

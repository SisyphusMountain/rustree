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

# There is deliberately no allow-list here.  Every difference this script can
# find is either a stub that needs updating or a class that needs registering,
# and both are cheap to fix; recording a difference instead of fixing it just
# hides it.  Module-level *type aliases* are recognised structurally (see
# ``is_type_alias``) rather than named individually, because they are a
# static-typing construct with no runtime counterpart by definition.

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


def is_type_alias(node: ast.stmt) -> bool:
    """Is this module-level statement a type alias rather than a runtime name?

    Recognised structurally, so new aliases never need allow-listing:

    * ``type X = ...``                       (PEP 695)
    * ``X: TypeAlias = ...``                 (PEP 613)
    * ``X = Union[A, B]`` / ``X = List[int]`` (subscripted typing form)
    * ``X = A | B``                          (PEP 604 union)

    A plain ``X: int`` declaration is *not* an alias: it declares a constant the
    compiled module is expected to provide.
    """
    if isinstance(node, getattr(ast, "TypeAlias", ())):  # py3.12+, `type X = ...`
        return True
    if isinstance(node, ast.AnnAssign):
        annotation = node.annotation
        if isinstance(annotation, ast.Name) and annotation.id == "TypeAlias":
            return True
        if isinstance(annotation, ast.Attribute) and annotation.attr == "TypeAlias":
            return True
        return False
    if isinstance(node, ast.Assign):
        value = node.value
        if isinstance(value, ast.Subscript):
            return True
        if isinstance(value, ast.BinOp) and isinstance(value.op, ast.BitOr):
            return True
    return False


def stub_api(stub_path: Path) -> tuple[dict[str, set[str]], set[str]]:
    tree = ast.parse(stub_path.read_text(), filename=str(stub_path))
    classes: dict[str, set[str]] = {}
    names: set[str] = set()

    for node in tree.body:
        if isinstance(node, ast.ClassDef):
            classes[node.name] = stub_class_members(node)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            names.add(node.name)
        elif is_type_alias(node):
            continue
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

    for cls_name in sorted(runtime_classes):
        if cls_name not in stub_classes:
            missing.append(f"class {cls_name!r} missing from stub")
            continue
        declared = stub_classes[cls_name]
        for member in sorted(runtime_classes[cls_name]):
            if member.startswith("__") and member not in CHECKED_DUNDERS:
                continue
            if member in declared:
                continue
            missing.append(f"{cls_name}.{member} missing from stub")

    for name in sorted(stub_names):
        if name not in runtime_names and name not in runtime_classes:
            stub_only.append(f"function/constant {name!r} declared in stub only")

    for cls_name in sorted(stub_classes):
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

    failed = bool(missing) or (bool(stub_only) and not args.no_stub_only)
    if failed:
        print("\nrustree.pyi is out of sync with the compiled module.")
        return 1

    print("\nrustree.pyi matches the compiled module.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

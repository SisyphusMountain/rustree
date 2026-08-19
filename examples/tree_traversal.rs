// Tree traversal example — demonstrates PreOrder, InOrder and PostOrder on FlatTree.

use rustree::newick::parse_newick;
use rustree::node::{HasName, TraversalOrder};

fn print_traversal_names<T, I>(iter: I)
where
    I: Iterator<Item = T>,
    T: HasName,
{
    for node in iter {
        println!("{}", node.name());
    }
}

fn main() {
    // Parsing yields a FlatTree directly: an arena of nodes indexed by position.
    let tree = parse_newick("(left:0.0,right:0.0)root:0.0;").expect("valid Newick");

    println!("Preorder traversal:");
    print_traversal_names(tree.iter(TraversalOrder::PreOrder));

    println!("\nInorder traversal:");
    print_traversal_names(tree.iter(TraversalOrder::InOrder));

    println!("\nPostorder traversal:");
    print_traversal_names(tree.iter(TraversalOrder::PostOrder));
}

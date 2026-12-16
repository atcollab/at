"""Check that dynamically attached Lattice methods are declared for static tools.
The check reads the source files: it does not import AT.
"""

from __future__ import annotations

import ast
from pathlib import Path

AT_DIR = Path(__file__).resolve().parents[1] / "at"
LATTICE_FILE = AT_DIR / "lattice" / "lattice_object.py"

# Deprecated attributes intentionally hidden from completion
NOT_DECLARED = {
    "bool_refpts",
    "get_cells",
    "get_refpts",
    "lattice_pass",
    "mat_file",
    "mat_key",
    "uint32_refpts",
}


def _attached_names() -> dict[str, str]:
    """Names assigned as ``Lattice.<name> = ...`` at module level in AT."""
    attached = {}
    for path in AT_DIR.rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in tree.body:
            if isinstance(node, ast.Assign):
                targets = node.targets
            elif isinstance(node, ast.AnnAssign):
                targets = [node.target]
            else:
                continue
            for target in targets:
                if (
                    isinstance(target, ast.Attribute)
                    and isinstance(target.value, ast.Name)
                    and target.value.id == "Lattice"
                ):
                    attached[target.attr] = str(path.relative_to(AT_DIR))
    return attached


def _declared_names() -> set[str]:
    """Public names defined in the TYPE_CHECKING block of the Lattice class."""
    tree = ast.parse(LATTICE_FILE.read_text(encoding="utf-8"))
    cls = next(
        node
        for node in tree.body
        if isinstance(node, ast.ClassDef) and node.name == "Lattice"
    )
    blocks = [
        node
        for node in cls.body
        if isinstance(node, ast.If)
        and isinstance(node.test, ast.Name)
        and node.test.id == "TYPE_CHECKING"
    ]
    assert blocks, "No 'if TYPE_CHECKING:' block in the Lattice class"

    declared = set()
    for block in blocks:
        for node in block.body:
            if isinstance(node, ast.ImportFrom | ast.Import):
                declared.update(a.asname or a.name for a in node.names)
            elif isinstance(node, ast.Assign):
                declared.update(
                    t.id for t in node.targets if isinstance(t, ast.Name)
                )
            elif isinstance(node, ast.AnnAssign) and isinstance(
                node.target, ast.Name
            ):
                declared.add(node.target.id)
            elif isinstance(node, ast.FunctionDef):
                declared.add(node.name)
    return {name for name in declared if not name.startswith("_")}


def test_attached_methods_are_declared():
    attached = _attached_names()
    declared = _declared_names()
    missing = {
        name: where
        for name, where in attached.items()
        if name not in declared and name not in NOT_DECLARED
    }
    assert not missing, (
        "Attributes attached to Lattice but not declared in the "
        "'if TYPE_CHECKING:' block of the Lattice class "
        f"(at/lattice/lattice_object.py): {missing}"
    )


def test_declared_methods_are_attached():
    attached = _attached_names()
    stale = _declared_names() - attached.keys()
    assert not stale, (
        "Names declared in the 'if TYPE_CHECKING:' block of the Lattice class "
        f"but never attached to Lattice: {sorted(stale)}"
    )


def test_not_declared_list_is_current():
    attached = _attached_names()
    unused = NOT_DECLARED - attached.keys()
    assert not unused, f"Remove from NOT_DECLARED, no longer attached: {unused}"

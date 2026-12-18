"""Check that dynamically attached methods are declared for static tools such as vscode.
The check reads the source files: it does not import AT.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

AT_DIR = Path(__file__).resolve().parents[1] / "at"

# class name: (file defining the class, attributes intentionally not declared)
CLASSES = {
    "Lattice": (
        AT_DIR / "lattice" / "lattice_object.py",
        # Deprecated attributes hidden from completion
        {
            "bool_refpts",
            "get_cells",
            "get_refpts",
            "lattice_pass",
            "mat_file",
            "mat_key",
            "uint32_refpts",
        },
    ),
    "Element": (
        AT_DIR / "lattice" / "elements" / "element_object.py",
        set(),
    ),
    "Dipole": (
        AT_DIR / "lattice" / "elements" / "magnet_elements.py",
        set(),
    ),
    "ResponseMatrix": (
        AT_DIR / "latticetools" / "response_matrix.py",
        set(),
    ),
}


def _attached_names(clsname: str) -> dict[str, str]:
    """Names assigned as ``<clsname>.<name> = ...`` at module level in AT."""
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
                    and target.value.id == clsname
                ):
                    attached[target.attr] = str(path.relative_to(AT_DIR))
    return attached


def _declared_names(clsname: str, path: Path) -> set[str]:
    """Public names defined in the TYPE_CHECKING block of the class."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    cls = next(
        node
        for node in tree.body
        if isinstance(node, ast.ClassDef) and node.name == clsname
    )
    blocks = [
        node
        for node in cls.body
        if isinstance(node, ast.If)
        and isinstance(node.test, ast.Name)
        and node.test.id == "TYPE_CHECKING"
    ]
    assert blocks, f"No 'if TYPE_CHECKING:' block in the {clsname} class"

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


@pytest.mark.parametrize("clsname", CLASSES)
def test_attached_methods_are_declared(clsname):
    path, not_declared = CLASSES[clsname]
    attached = _attached_names(clsname)
    declared = _declared_names(clsname, path)
    missing = {
        name: where
        for name, where in attached.items()
        if name not in declared and name not in not_declared
    }
    assert not missing, (
        f"Attributes attached to {clsname} but not declared in the "
        f"'if TYPE_CHECKING:' block of the {clsname} class "
        f"({path.relative_to(AT_DIR.parent)}): {missing}"
    )


@pytest.mark.parametrize("clsname", CLASSES)
def test_declared_methods_are_attached(clsname):
    path, _ = CLASSES[clsname]
    attached = _attached_names(clsname)
    stale = _declared_names(clsname, path) - attached.keys()
    assert not stale, (
        f"Names declared in the 'if TYPE_CHECKING:' block of the {clsname} "
        f"class but never attached to {clsname}: {sorted(stale)}"
    )


@pytest.mark.parametrize("clsname", CLASSES)
def test_not_declared_list_is_current(clsname):
    _, not_declared = CLASSES[clsname]
    unused = not_declared - _attached_names(clsname).keys()
    assert not unused, (
        f"Remove from the {clsname} exclusion list, no longer attached: {unused}"
    )

"""Build objects from their python :py:func:`repr` string, without evaluating it.

The strings come from lattice files, which may have been written by anybody.
"""

from __future__ import annotations

__all__ = ["from_repr"]

import ast
import operator
from typing import Any

import numpy as np

from at.lattice import Element, Particle

# Names which may be called, in addition to the numpy scalar types
_CALLABLES = {cls.__name__: cls for cls in Element.subclasses()}
_CALLABLES.update(Particle=Particle, array=np.array)

_CONSTANTS = {
    "NaN": np.nan,
    "nan": np.nan,
    "inf": np.inf,
    "True_": np.True_,
    "False_": np.False_,
}

_UNARY = {ast.UAdd: operator.pos, ast.USub: operator.neg}

_BINARY = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
}


def _numpy_scalar(name: str) -> type[np.generic] | None:
    """Return the numpy scalar type with the given name, or None."""
    scalar = getattr(np, name, None)
    if isinstance(scalar, type) and issubclass(scalar, np.generic):
        return scalar
    return None


def _number(node: ast.expr) -> float | complex:
    """Build the operand of an arithmetic operation."""
    value = _build(node)
    if not isinstance(value, (int, float, complex, np.number)):
        msg = f"Not a number: {ast.unparse(node)}"
        raise ValueError(msg)  # noqa: TRY004
    return value


def _build(node: ast.expr | None) -> Any:
    """Build the object described by a node of the syntax tree."""
    match node:
        case ast.Constant():
            return node.value
        case ast.List():
            return [_build(item) for item in node.elts]
        case ast.Tuple():
            return tuple(_build(item) for item in node.elts)
        case ast.Set():
            return {_build(item) for item in node.elts}
        case ast.Dict():
            items = zip(node.keys, node.values, strict=True)
            return {_build(key): _build(value) for key, value in items}
        case ast.UnaryOp() if type(node.op) in _UNARY:
            return _UNARY[type(node.op)](_number(node.operand))
        case ast.BinOp() if type(node.op) in _BINARY:
            return _BINARY[type(node.op)](_number(node.left), _number(node.right))
        case ast.Name(id=name) | ast.Attribute(value=ast.Name(id="np"), attr=name):
            value = _CONSTANTS.get(name, _numpy_scalar(name))
            if value is not None:
                return value
        case ast.Call(
            func=ast.Name(id=name) | ast.Attribute(value=ast.Name(id="np"), attr=name)
        ):
            func = _CALLABLES.get(name, _numpy_scalar(name))
            if func is not None:
                args = [_build(arg) for arg in node.args]
                kwargs = {kw.arg: _build(kw.value) for kw in node.keywords if kw.arg}
                if len(kwargs) == len(node.keywords):
                    return func(*args, **kwargs)
    msg = f"Not allowed in a lattice file: {ast.unparse(node) if node else '**'}"
    raise ValueError(msg)


def from_repr(string: str) -> Any:
    """Build an object from its python :py:func:`repr` string.

    Only literals, arithmetic on numbers, AT elements, particles, and numpy arrays
    and scalars are accepted. Nothing else is looked up or called.

    Parameters:
        string:     String representation of the object

    Returns:
        obj:        New object

    Raises:
        SyntaxError:    *string* is not a python expression
        ValueError:     *string* contains anything else than the accepted items
    """
    return _build(ast.parse(string.strip(), mode="eval").body)

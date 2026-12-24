"""Ketchen magnetometer at 4.2 K."""
__version__ = "1.5.2"
from .parameters import BASE, Config, independent_inputs
from .model import evaluate, Solver
from .network import resolve
from .optimize import optimize





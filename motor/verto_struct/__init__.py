"""verto_struct — motor de análise estrutural computacional (pórticos e treliças planas).

Etapa 1-2 do roadmap de Engenharia Estrutural Computacional do projeto Verto.AI.
"""
__version__ = "0.13.0"

from .model import Model, Material, Section, ModelError  # noqa: E402
from .solver import solve, solve_cases, combine, buckling, MechanismError, StabilityError  # noqa: E402
from .verification import check_all, assert_all, compare  # noqa: E402

__all__ = ["Model", "Material", "Section", "ModelError", "solve", "solve_cases", "combine",
           "MechanismError", "StabilityError", "buckling", "check_all", "assert_all", "compare", "__version__"]

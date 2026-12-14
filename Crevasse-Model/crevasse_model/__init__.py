"""Quasi-2D BRT (2003) morphodynamic bifurcation model for Lower Mississippi River crevasses."""

from .config import (ScenarioConfig, get_neptune_pass_config, get_pre_orcc_config,
                     get_present_orcc_config, get_symmetric_benchmark_config)
from .brt_solver import BRTSolver, RunResult, analytic_beta_c, numerical_beta_c, bifurcation_diagram

__version__ = "1.0.0"
__all__ = ["ScenarioConfig", "get_pre_orcc_config", "get_present_orcc_config",
           "get_neptune_pass_config", "get_symmetric_benchmark_config", "BRTSolver", "RunResult",
           "analytic_beta_c", "numerical_beta_c", "bifurcation_diagram"]

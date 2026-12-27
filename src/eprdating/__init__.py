"""EPRdating — ESR/EPR dating in Python.

Pipeline: spectra → intensity → dose-response → De → dose rate → age.
"""

from ._types import Value
from .age import AgeMC, AgeResult, DoseMC, DoseRateComponent, ToothSample, age_from_dose_rate, solve_age
from .beta import BetaGeometry
from .budget import ErrorBudget, error_budget
from .dose_rate import (
    Sediment,
    available_factor_sets,
    conversion_factors,
    cosmic_dose_rate,
    cosmic_history,
    matrix_dose_rates,
    water_correction,
)
from .doseresponse import DoseResponseResult, bootstrap_De, fit_dose_response
from .history import History
from .i18n import get_language, language, set_language
from .onegroup import Material, ToothLayers, compound, dentine_material, mixture, sediment_material
from .record import load_record, save_record
from .report import write_report
from .series import USeries
from .uptake import DelayedUptake, EarlyUptake, LinearUptake, USModel
from .usesr import UseriesData, USESRSample

__version__ = "0.3.0.dev0"

__all__ = [
    "AgeMC",
    "AgeResult",
    "BetaGeometry",
    "DelayedUptake",
    "DoseMC",
    "DoseRateComponent",
    "DoseResponseResult",
    "EarlyUptake",
    "ErrorBudget",
    "History",
    "LinearUptake",
    "Material",
    "Sediment",
    "ToothLayers",
    "ToothSample",
    "USESRSample",
    "USModel",
    "USeries",
    "UseriesData",
    "Value",
    "age_from_dose_rate",
    "available_factor_sets",
    "bootstrap_De",
    "compound",
    "conversion_factors",
    "cosmic_dose_rate",
    "cosmic_history",
    "dentine_material",
    "error_budget",
    "fit_dose_response",
    "get_language",
    "language",
    "load_record",
    "matrix_dose_rates",
    "mixture",
    "save_record",
    "sediment_material",
    "set_language",
    "solve_age",
    "water_correction",
    "write_report",
]

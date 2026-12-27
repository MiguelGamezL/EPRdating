"""EPRdating — ESR/EPR dating in Python.

Pipeline: spectra → intensity → dose-response → De → dose rate → age.
"""

from ._types import Value
from .age import AgeMC, AgeResult, DoseMC, DoseRateComponent, ToothSample, age_from_dose_rate, solve_age
from .batch import run_batch, write_template
from .beta import BetaGeometry
from .budget import ErrorBudget, error_budget
from .clay import ClaySample, fluence_to_dose
from .dose_rate import (
    Sediment,
    available_factor_sets,
    conversion_factors,
    cosmic_dose_rate,
    cosmic_history,
    matrix_dose_rates,
    water_correction,
)
from .doseresponse import DoseResponseResult, bootstrap_De, f_test, fit_dose_response
from .history import History
from .i18n import get_language, language, set_language
from .joint import JointAge, combine_ages, joint_age
from .onegroup import Material, ToothLayers, compound, dentine_material, mixture, sediment_material
from .plan import plan_series
from .record import load_record, save_record
from .report import write_batch_report, write_report
from .series import USeries
from .uptake import AUModel, DelayedUptake, EarlyUptake, LinearUptake, USModel
from .usesr import UseriesData, USESRSample

__version__ = "0.5.0.dev0"

__all__ = [
    "AUModel",
    "AgeMC",
    "AgeResult",
    "BetaGeometry",
    "ClaySample",
    "DelayedUptake",
    "DoseMC",
    "DoseRateComponent",
    "DoseResponseResult",
    "EarlyUptake",
    "ErrorBudget",
    "History",
    "JointAge",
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
    "combine_ages",
    "compound",
    "conversion_factors",
    "cosmic_dose_rate",
    "cosmic_history",
    "dentine_material",
    "error_budget",
    "f_test",
    "fit_dose_response",
    "fluence_to_dose",
    "get_language",
    "joint_age",
    "language",
    "load_record",
    "matrix_dose_rates",
    "mixture",
    "plan_series",
    "run_batch",
    "save_record",
    "sediment_material",
    "set_language",
    "solve_age",
    "water_correction",
    "write_batch_report",
    "write_report",
    "write_template",
]

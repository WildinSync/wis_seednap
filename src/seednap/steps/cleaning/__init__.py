"""Control decontamination (cleaning) for SeeDNAP abundance tables.

Subtracts (or removes) OTU/ASV reads that appear in negative controls, matching each blank
to the samples of its batch (``cleaning.batch_by`` column of the per-sample sheet). See
:mod:`seednap.steps.cleaning.processor`.
"""

from seednap.steps.cleaning.processor import (
    CleaningProcessor,
    CleaningResult,
    read_batch_column,
)

__all__ = ["CleaningProcessor", "CleaningResult", "read_batch_column"]

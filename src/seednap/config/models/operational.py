"""Post-processing & operational config: cleaning, logging, step order."""

from typing import Any, List, Literal

from pydantic import Field, model_validator

from seednap.config.models.base import StrictModel

# Valid pipeline stages. `pipeline.steps` is the single source of truth for what runs and in
# what order; a stage runs iff listed. dada2 and swarm are mutually exclusive feature paths.
VALID_STEPS = ("demultiplex", "trim", "dada2", "swarm", "taxonomy", "clean", "export", "report")


# ===========================================================================
# POST-PROCESSING & OPERATIONAL: control decontamination, logging, step order
# ===========================================================================


class CleaningConfig(StrictModel):
    """Control decontamination (cleaning) of the abundance table (step ``clean``).

    Negative controls (blanks) are the rows of ``metadata.samples`` whose ``samp_category``
    is ``negative control`` (sample names are used only for rows without one). Each blank
    cleans the samples that share its value in the ``batch_by`` column; a blank with no
    value there cleans every sample. Without ``metadata.samples`` the blanks are found by
    name and every blank cleans every sample (``[WARN]``).

    Attributes:
        mode: What the long export keeps. ``flag``: both ``original_read_count`` and
            ``cleaned_read_count`` (plus ``in_negative_control``), so nothing is lost and the
            cleaning can be reviewed. ``remove``: only the cleaned count, as ``nb_reads``.
        method: How a sample's reads are cleaned for an OTU seen in its blank(s).
            ``subtract``: remove the blank's read count (the largest one when several blanks
            apply), never below 0. ``remove_all``: set the OTU to 0 in that sample.
        batch_by: Column of ``metadata.samples`` grouping each blank with the samples
            processed with it (matched case-insensitively). ``"all"``, or a column missing
            from the sheet (with a ``[WARN]``), makes every blank clean every sample.
        low_read_threshold: The long export gets a ``low_read_flag`` column, True where the
            cleaned read count is below this number.
    """

    mode: Literal["flag", "remove"] = Field(
        default="flag",
        description="flag: export original_read_count + cleaned_read_count; "
                    "remove: export only the cleaned count (nb_reads)",
    )
    method: Literal["subtract", "remove_all"] = Field(
        default="subtract",
        description="subtract: remove the blank's read count; remove_all: set the OTU to 0",
    )
    batch_by: str = Field(
        default="extraction_batch_id",
        min_length=1,
        description="metadata.samples column grouping blanks with their samples; 'all' = no batches",
    )
    low_read_threshold: int = Field(
        default=10,
        ge=0,
        description="Export low_read_flag = cleaned read count below this number",
    )

    @model_validator(mode="before")
    @classmethod
    def _reject_old_mode(cls, data: Any) -> Any:
        """Explain the old ``mode: subtract`` instead of a bare 'invalid literal' error.

        Args:
            data: The raw ``cleaning`` mapping.

        Returns:
            ``data`` unchanged.

        Raises:
            ValueError: ``mode`` is ``subtract`` (renamed: now ``method``).
        """
        if isinstance(data, dict) and data.get("mode") == "subtract":
            raise ValueError(
                "cleaning.mode 'subtract' was split in two: set cleaning.method to 'subtract' "
                "(remove the blank's read count) or 'remove_all' (set the OTU to 0), and "
                "cleaning.mode to 'flag' (export original and cleaned counts) or 'remove' "
                "(export only the cleaned count)"
            )
        return data


class LoggingConfig(StrictModel):
    """Run logging configuration.

    Attributes:
        level: Minimum log level emitted (DEBUG / INFO / WARNING / ERROR).
        format: Log line format (simple / detailed / json).
        file: Write logs to the run log file.
        console: Write logs to the console.
    """

    level: Literal["DEBUG", "INFO", "WARNING", "ERROR"] = Field(
        default="INFO", description="Logging level"
    )
    format: Literal["simple", "detailed", "json"] = Field(
        default="detailed", description="Log format"
    )
    file: bool = Field(default=True, description="Write logs to file")
    console: bool = Field(default=True, description="Write logs to console")


class PipelineStepsConfig(StrictModel):
    """Ordered list of pipeline stages to run.

    ``steps`` is the single source of truth for what runs and in what order: a stage runs iff
    it is listed, and each stage reads its own config section for parameters (defaults if the
    section is omitted). The order is validated against stage dependencies at load time.
    """

    steps: List[str] = Field(
        default=["trim", "dada2", "taxonomy", "export", "report"],
        description=(
            "Pipeline stages to run, in order; a stage runs iff listed. "
            f"Valid stages: {', '.join(VALID_STEPS)}. dada2 and swarm are mutually exclusive."
        ),
    )

    @model_validator(mode="after")
    def _validate_step_dependencies(self) -> "PipelineStepsConfig":
        """Reject unknown stages, duplicates, both feature paths, and invalid ordering.

        Each message names the offending stage and the exact fix so an error at load time is
        self-explanatory rather than a mid-run crash.

        Returns:
            The validated model (``self``) unchanged when the step list is consistent.

        Raises:
            ValueError: if ``steps`` lists an unknown stage; lists a stage more than once;
                lists both ``dada2`` and ``swarm`` (mutually exclusive feature paths); or
                violates an ordering dependency (demultiplex before trim; a feature path
                before trim; taxonomy/clean after a feature path; clean after taxonomy;
                export after taxonomy; clean before export).
        """
        steps = self.steps
        unknown = [s for s in steps if s not in VALID_STEPS]
        if unknown:
            raise ValueError(
                f"pipeline.steps lists unknown stage(s) {unknown}. "
                f"Valid stages are: {', '.join(VALID_STEPS)}."
            )
        dupes = sorted({s for s in steps if steps.count(s) > 1})
        if dupes:
            raise ValueError(
                f"pipeline.steps lists duplicate stage(s) {dupes}; list each stage at most once."
            )
        if "dada2" in steps and "swarm" in steps:
            raise ValueError(
                "pipeline.steps lists both 'dada2' and 'swarm', but they are mutually exclusive "
                "feature-generation paths (DADA2 ASVs vs SWARM OTUs). Keep exactly one."
            )

        pos = {s: i for i, s in enumerate(steps)}

        def requires_before(stage: str, prereq: str) -> None:
            """Require ``prereq`` present and earlier than ``stage`` when ``stage`` is listed.

            No-op if ``stage`` is not in the step list.

            Args:
                stage: The dependent stage whose prerequisite is being checked.
                prereq: The stage that must appear before ``stage``.

            Raises:
                ValueError: if ``stage`` is listed but ``prereq`` is absent, or ``prereq``
                    appears after ``stage``.
            """
            if stage in pos:
                if prereq not in pos:
                    raise ValueError(
                        f"pipeline.steps: '{stage}' requires '{prereq}' earlier in the list; "
                        f"add '{prereq}' before '{stage}'."
                    )
                if pos[prereq] > pos[stage]:
                    raise ValueError(
                        f"pipeline.steps: '{stage}' must come after '{prereq}'; reorder the list."
                    )

        # demultiplex (if present) precedes trim
        if "demultiplex" in pos and "trim" in pos and pos["demultiplex"] > pos["trim"]:
            raise ValueError("pipeline.steps: 'demultiplex' must come before 'trim'.")
        # feature paths need trim earlier
        requires_before("dada2", "trim")
        requires_before("swarm", "trim")
        # stages that consume the abundance table need a feature path earlier.
        # taxonomy/clean accept whichever feature path is present (dada2 OR swarm, which are
        # mutually exclusive), so they can't use requires_before (which names one prereq).
        feature_steps = [f for f in ("dada2", "swarm") if f in pos]
        for consumer in ("taxonomy", "clean"):
            if consumer in pos:
                if not feature_steps:
                    raise ValueError(
                        f"pipeline.steps: '{consumer}' requires a feature step ('dada2' or "
                        f"'swarm') earlier in the list."
                    )
                if not any(pos[f] < pos[consumer] for f in feature_steps):
                    raise ValueError(
                        f"pipeline.steps: '{consumer}' must come after '{feature_steps[0]}'."
                    )
        # clean consumes the taxonomy-annotated table, so it must follow taxonomy.
        requires_before("clean", "taxonomy")
        # export needs taxonomy earlier
        requires_before("export", "taxonomy")
        # when cleaning is requested, export must use the cleaned table, so clean
        # must come before export; otherwise export silently emits uncleaned counts.
        if "clean" in pos and "export" in pos and pos["clean"] > pos["export"]:
            raise ValueError(
                "pipeline.steps: 'clean' must come before 'export'; otherwise export "
                "would emit the uncleaned abundance table while you asked for control "
                "decontamination. Reorder the list so 'clean' precedes 'export'."
            )
        return self

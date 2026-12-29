# Merge Notes (`feature/preclinical-tables` → `feature/HE-integration`)

This document records schema, model, and environment differences introduced when integrating `origin/feature/preclinical-tables` (`8c5cdd9`) into `feature/HE-integration`.

## 1. ORM Class Rename: `PreClinicalDataset` → `Dataset`

- **Change:** In `seeding/models/tables.py`, the SQLAlchemy ORM class `PreClinicalDataset` was renamed to `Dataset` on `feature/HE-integration` because both clinical (`clinical_sample`) and preclinical (`pre_clinical_cell_line`, `pre_clinical_sample`, `pre_clinical_treatment_response`) tables now reference it.
- **Database table unchanged:** The underlying MySQL table name is still `datasets` (`__tablename__ = "datasets"`). No SQL table rename or data migration is required.
- **Scripts updated during this merge:**
  - `seeding/scripts/preclinical_seed_gdscv1.py` (added on `feature/preclinical-tables` with `PreClinicalDataset`)
  - `seeding/scripts/preclinical_seed_mclp.py` (added on `feature/preclinical-tables` with `PreClinicalDataset`)
  - Previously updated on `feature/HE-integration`: `preclinical_seed_ccle.py`, `preclinical_seed_ctrpv2.py`, `preclinical_seed_gcsi.py`, `preclinical_seed_gdscv2.py`, `preclinical_seed_prism.py`, and `preclinical_seeding_coordinator.py`.
- **Action needed later:** Any unmerged branches, local scripts, notebooks, or downstream consumers that still run `from seeding.models.tables import PreClinicalDataset` (or reference `PreClinicalDataset` directly) will raise an `ImportError` until updated to `Dataset`.

## 2. Other Integration Changes

- **Combined schema (`seeding/models/tables.py`):**
  - Retained all clinical tables (`ClinicalSample`, `ClinicalAntigen`, `ClinicalProbe`, `ClinicalRNA`, `ClinicalMutation`, `ClinicalCNV`, `ClinicalRPPA`, `ClinicalMiRNA`, `ClinicalMethylation`, `ClinicalSlide`, `ClinicalTile`, `ClinicalEmbedding`).
  - Integrated preclinical additions (`PreClinicalCopyNumberVariation.category`, `PreClinicalSample` relationships, and `PreClinicalMirna`, `PreClinicalRppa`, `PreClinicalMethylationTss1kb`, `PreClinicalMassSpecIntensity`).
  - Fixed `ClinicalMutation.mutation` type annotation from `Mapped[Boolean | None]` to `Mapped[bool | None]`.
- **Preclinical coordinator (`seeding/scripts/preclinical_seeding_coordinator.py`):**
  - Updated `Base.metadata.create_all(...)` to include all 15 preclinical tables (`Dataset`, `PreClinicalCellLine`, `PreClinicalCellLineInfo`, `PreClinicalSample`, `PreClinicalTreatmentResponse`, `PreClinicalDrug`, `PreClinicalGene`, `PreClinicalRnaSeq`, `PreClinicalMicroarray`, `PreClinicalCopyNumberVariation`, `PreClinicalMutation`, `PreClinicalMirna`, `PreClinicalRppa`, `PreClinicalMethylationTss1kb`, `PreClinicalMassSpecIntensity`).
- **Environment (`pixi.toml` & `pixi.lock`):**
  - Combined `pytorch` with the `bioconda` channel and R/Bioconductor preclinical dependencies and regenerated `pixi.lock`.
- **Repository hygiene:**
  - Untracked `.DS_Store` files (`.DS_Store`, `extraction/.DS_Store`, `extraction/data/.DS_Store`) and all `__pycache__/*.pyc` bytecode files, and combined `.gitignore` rules from both branches.

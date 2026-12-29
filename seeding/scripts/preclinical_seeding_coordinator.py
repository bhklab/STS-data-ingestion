from .seeding_coordinator_engine import alchemy_engine

from ..models.tables import (
    Base,
    Dataset,
    PreClinicalCellLine,
    PreClinicalCellLineInfo,
    PreClinicalSample,
    PreClinicalTreatmentResponse,
    PreClinicalDrug,
    PreClinicalGene,
    PreClinicalRnaSeq,
    PreClinicalMicroarray,
    PreClinicalCopyNumberVariation,
    PreClinicalMutation,
    PreClinicalMirna,
    PreClinicalRppa,
    PreClinicalMethylationTss1kb,
    PreClinicalMassSpecIntensity,
)


def main():
    Base.metadata.create_all(
        bind=alchemy_engine(),
        tables=[
            Dataset.__table__,
            PreClinicalCellLine.__table__,
            PreClinicalCellLineInfo.__table__,
            PreClinicalSample.__table__,
            PreClinicalTreatmentResponse.__table__,
            PreClinicalDrug.__table__,
            PreClinicalGene.__table__,
            PreClinicalRnaSeq.__table__,
            PreClinicalMicroarray.__table__,
            PreClinicalCopyNumberVariation.__table__,
            PreClinicalMutation.__table__,
            PreClinicalMirna.__table__,
            PreClinicalRppa.__table__,
            PreClinicalMethylationTss1kb.__table__,
            PreClinicalMassSpecIntensity.__table__,
        ],
    )


if __name__ == "__main__":
    main()

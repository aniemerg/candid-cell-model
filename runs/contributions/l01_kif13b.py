"""Q9NQT8. MARK2 modification allows KIF13B to retain YWHAB.

PMID 20194617 identifies Ser1381 and Ser1410 and reports increased
14-3-3 beta association following Par1b phosphorylation. Follow one
accessible stalk per KIF13B chain. As for PAR3, lump the paired marks
and let one bound beta adaptor unit protect them from reset. Supply
a fixed cortical-accessible cohort. No directional cargo flux inferred.

At fixed MARK2 compare PAR3 adaptor binding and cortical recovery
as KIF13B varies. Count available, marked and retained chains together,
two phosphate equivalents per modified state and one YWHAB per
retained chain. No hepatocyte lifetime transfer to neuronal cortex.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_mark2 import (
    PolarityExclusion, AdaptorProtection, enzyme, ywhab, atp_c, adp_c, phosphate_c,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotorExclusion(PolarityExclusion):
    source = (
        "Borrow MARK2 pair transfer 1/T at unit ATP and kinase, two "
        "ATP per stalk, and 2 T phosphatase dwell before reuse. "
        "Treat the entire mobile input as cortex-accessible."
    )


class MotorProtection(AdaptorProtection):
    source = "Assume YWHAB capture 1/(U T) and 2 T residence matching PAR3."


mobile, marked, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_kif13b", "kif13b_ps1381_ps1410", "diphospho_kif13b_ywhab",
))
parts: tuple[Component, ...] = (
    MotorExclusion(enzyme=enzyme, cortical=mobile, marked=marked, mobile=mobile,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
    MotorProtection(available=ywhab, substrate=marked, protected=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

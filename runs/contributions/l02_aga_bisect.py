"""Human-GEM MAR07585, BiGG n2m2nmasn, P20933 RHEA:11544.
Select the bisected biantennary glycoasparagine after proteolysis
and core defucosylation. Resolve the protein placeholder as a free
Asn conjugate. Hydrolysis yields aspartate and glycosylamine, then
ammonium and a free glycan. PMID 3149519 rat lysosomes supports
AGA before chitobiase. Extrapolate to this accessible human cohort.

Retain the bisecting residue after CTBS. Avoid routing to ordinary
two-arm substrate until branch removal is resolved. Count five
GlcNAc per input, four after CTBS plus one in free sugar salvage.
Compare SLC12A9 ammonium demand and NAGK use at equal AGA input.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_aga import GlycoasparagineCleavage, active, asp, trapped
from runs.contributions.l03_ctbs import Chitobiase, active as ctbs, lumen
from runs.contributions.l08_zinc import lysosome
from runs.nuclear_inventory import cell


class BisectedRelease(GlycoasparagineCleavage):
    source = (
        "Assume the short substrate AGA 1/(U T) rate and 2/T "
        "glycosylamine hydrolysis. No inferred branch preference."
    )


substrate, amine, glycan, trimmed = states = tuple(
    cell.stock(lysosome, "bisected_g0_" + label, U)
    for label in ("asn", "glycosylamine", "free", "one_core_glcnac")
)
parts: tuple[Component, ...] = (
    BisectedRelease(enzyme=active, substrate=substrate, intermediate=amine, aspartate=asp,
                    sugar=glycan, ammonium=trapped),
    Chitobiase(enzyme=ctbs, intact=glycan, trimmed=trimmed, sugar=lumen).named("ctbs_bisected"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

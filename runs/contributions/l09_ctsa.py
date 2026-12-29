"""P10619. PMID 33980489 reports a mouse lysosomal core of
three CTSA and three GLB1 dimers. Borrow this architecture for
human lysosomes. Count assembled material in paired monomer units,
six per core, with rapid oligomer equilibration assumed. Ignore
NEU1-containing assemblies and CTSA protease chemistry. Compare
GLB1 availability for keratan and galactose release from LacCer.
Hepatocyte 43.017/46.411 h (PMID 29449567) cannot set T or
separate free and bound CTSA loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_gla import glb1, lysosome, laccer, glc_in, sugar, TerminalGalactose
from runs.contributions.l10_saposin_b import saposin_b
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysosomalProtection(InhibitorBinding):
    source = (
        "Assume 1 T capture at unit partner with 2 T mean residence. "
        "Exclude assembled GLB1 from idle loss until release."
    )


class ProtectedGalactosidase(TerminalGalactose):
    source = (
        "Assume unchanged 1/T cleavage and 1 U half-scale per GLB1 "
        "in the core. Restrict this cohort to presented LacCer over "
        "the pulse, requiring exchange for other substrates."
    )


free = cell.stock(lysosome, "available_ctsa", U)
paired = cell.stock(lysosome, "ctsa_glb1_core_site", U)
parts: tuple[Component, ...] = (
    LysosomalProtection(inhibitor=free, partner=glb1, bound=paired),
    ProtectedGalactosidase(enzyme=paired, substrate=laccer, residual=glc_in, galactose=sugar,
                           activator=saposin_b),
    Access(pool=free).named("lysosomal_ctsa_access"),
    Access(pool=laccer).named("lysosomal_laccer_access"),
    synthesis(free, 0 * U / T, source="Optional mature CTSA pulse."),
    degradation(free, 0.05 / T, source="Borrow free GLB1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, paired: 0 * U}

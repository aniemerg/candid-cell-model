"""Q711Q0 CEFIP. A Z-disc protein that parks FHL2 away from calcineurin.

Dierck et al. 2017 (PMID 28717008, J Biol Chem; neonatal rat
cardiomyocytes and mouse heart): CEFIP sits at the sarcomeric Z-disc,
binds FHL2 (two-hybrid, confirmed by coimmunoprecipitation), and its
overexpression raises calcineurin/NFAT output (the RCAN1-4 reporter)
and cell size, while knockdown blunts them. Hojayev et al. 2012
(Mol Cell Biol 32:4025; mouse heart and cardiomyocytes): FHL2 binds
calcineurin and represses calcineurin/NFAT signaling.

Recruited partner: FHL2, held 1:1 at Z-disc CEFIP. The contact and
the direction of the calcineurin effect are measured. That CEFIP acts
by withholding FHL2 from calcineurin is the assumed link between the
two, and the residue-level surfaces are not known.

Two steps, both drawing on the one FHL2 pool of l04_fhl2_ppara, whose
owner lumps rapid nucleus-cytoplasm exchange into a single free pool.
Free FHL2 holds one free calcineurin A (the l02_myoz3 pool) in an
inactive pair. CEFIP takes free FHL2, so fewer pairs form. Second
step affected: free calcineurin A available to calsarcin and CSRP3
Z-disc docking, CLMB recruitment and atrogin-1 tagging rises with
CEFIP at equal FHL2. FHL2 at CEFIP is also absent from its androgen
receptor hold.

Not modeled: NFAT dephosphorylation by this calcineurin pool. The
only NFAT reporter in the cell belongs to the AKAP5-anchored
calcineurin beta cohort of l02_akap5, so the NFAT readout of the
CEFIP effect is unknown here, not zero. FHL2 in either complex is
protected from its free first-order loss.

CEFIP is cardiac and skeletal muscle restricted. It starts absent
with zero supply, so the only default change is the FHL2 hold on
calcineurin when PPARA-induced FHL2 is present. Compare free
calcineurin A at equal FHL2 across a CEFIP pulse. Illustrative,
untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_myoz3 import calcineurin
from runs.contributions.l04_fhl2_ppara import fhl2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RepressorParking(Component):
    source = (
        "Q711Q0, PMID 28717008, Mol Cell Biol 32:4025. No affinity is "
        "reported for either contact. Assumed: 1/(U T) encounter and "
        "2 T residence for both, so neither partner is favored and "
        "the outcome follows the amounts. Each pair holds one FHL2."
    )
    repressor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    parked: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    restrain = cycle(rate=binding * repressor * enzyme,
                     per_cycle=[spend(1, repressor), spend(1, enzyme), form(1, held)])
    relieve = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, repressor), form(1, enzyme)])
    park = cycle(rate=binding * anchor * repressor,
                 per_cycle=[move(1, anchor, parked), spend(1, repressor)], publish_extent=True)
    unpark = cycle(rate=off * parked,
                   per_cycle=[move(1, parked, anchor), form(1, repressor)])


anchor, parked, held = states = tuple(
    cell.stock(cytosol, name, U) for name in ("z_disc_cefip", "z_disc_cefip_fhl2", "fhl2_ppp3ca")
)
parts: tuple[Component, ...] = (
    RepressorParking(repressor=fhl2, enzyme=calcineurin, held=held,
                     anchor=anchor, parked=parked).named("l05b_cefip_fhl2_parking"),
    Access(pool=anchor).named("l05b_cefip_access"),
    synthesis(anchor, 0 * U / T, source="Optional muscle CEFIP supply. No Translation makes it."),
    degradation(anchor, 0.05 / T, source="Assume 20 T lifetime of unoccupied CEFIP."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

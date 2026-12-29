"""Q8IWL3. HSCB and HSPA9 hand a 2Fe2S cluster to LYRM7-bound
UQCRFS1.

PMID 28380382 (Maio 2017): LYRM7 forms a transient subcomplex with
the Rieske protein UQCRFS1. HSC20 binds the LYR motif of LYRM7, and
the HSC20-HSPA9 pair with holo-ISCU forms a transfer complex that
meets this intermediate and promotes cluster transfer for complex III.
PMID 20668094 (Uhrigshardt 2010, HeLa): human HSC20 binds ISCU and
HSPA9 and its knockdown lowers Fe-S enzyme activities. Abstracts
give directions only, no rates.

l03_uqcrfs1 loads the LYRM7-bound protein from the small cluster
pool in one lumped step. This resolves the cochaperone step beside
it, as l02_hscb does for SDHB. For an exclusive comparison set
RieskeLoading.maturation in l03_uqcrfs1 to zero. The bound
intermediate reversibly takes one matrix HSCB and one HSPA9, the
same pools used by SDHB, NDUFS7 and import. One ATP and one
transferable 2Fe2S unit, standing for donation from holo-ISCU,
complete the handoff. HSCB, HSPA9 and LYRM7 return, and the folded
Rieske protein enters the BCS1L route to complex III.

Compare holo Rieske, complex III assembly, SDHB maturation and free
HSPA9 at matched apo inputs as HSCB varies. The packet's hepatocyte
abundance (9.95e4 copies per cell, median of 3, Niu et al. PMID
35579278) is whole-cell and is not used to rescale the 1 U matrix
HSCB of l03_ndufs8. Cytosolic HSCB (PMID 29309586) is not
represented. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_bcs1l import rieske
from runs.contributions.l03_ndufs8 import hscb, motor, small, atp_m, adp_m, phosphate
from runs.contributions.l03_uqcrfs1 import bound, factor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class RieskeHandoff(Component):
    source = (
        "PMID 28380382. Borrow the l02_hscb scales: 1/(U2 T) "
        "recruitment, 2 T escape, unit-input delivery and one HSPA9 "
        "ATP per concerted handoff. ISCU scaffold recycling and "
        "nucleotide exchange stay implicit. One cluster per protein. "
        "No measured rates."
    )
    bound: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=recruit * bound * helper * motor,
                 per_cycle=[move(1, bound, engaged), spend(1, helper), spend(1, motor)])
    abort = cycle(rate=escape * engaged,
                  per_cycle=[move(1, engaged, bound), form(1, helper), form(1, motor)])
    deliver = cycle(rate=delivery * engaged * cluster * atp,
                    per_cycle=[move(1, engaged, folded), spend(1, cluster), form(1, helper),
                               form(1, motor), form(1, factor), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


engaged = cell.stock(matrix, "hscb_hspa9_lyrm7_uqcrfs1", U)
parts: tuple[Component, ...] = (
    Access(pool=engaged).named("l02b_hscb_rieske_engaged_access"),
    RieskeHandoff(bound=bound, helper=hscb, motor=motor, engaged=engaged, cluster=small,
                  factor=factor, folded=rieske, atp=atp_m, adp=adp_m,
                  pi=phosphate).named("l02b_hscb_rieske_handoff"),
)
# Engaged holds one UQCRFS1, LYRM7, HSCB and HSPA9. Each folded
# protein made here carries one 2Fe2S unit.
start: dict[Stock, Quantity] = {engaged: 0 * U}

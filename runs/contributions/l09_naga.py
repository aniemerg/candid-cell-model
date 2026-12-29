"""A second GalNAc input for the existing lysosomal export route.

RHEA:48212 with PMID 9741689 gives this enzyme a glycosphingolipid
substrate as well: a blood-group A neolactoside loses its terminal
alpha-GalNAc and leaves the H-active, fucosylated chain. That cohort is
now carried here beside the glycopeptides, competing for the same dimers
through one saturation term and feeding the same released GalNAc, so
GALK2 salvage sees both. Its product is the IV(2)-alpha-Fuc-nLc4Cer that
FUCA1 defucosylates in l09_fuca1 (RHEA:49308), so the two lysosomal
exoglycosidases now work on one chain in sequence and the fucose salvage
that follows sees this cohort. Implemented, not exercised.

R03 P17050 row 185833 (IDA), PMID 19683538, recombinant human NAGA
structure and activity. Select terminal alpha-GalNAc on glycopeptides,
distinct from beta-linked GM2. Only one terminal cut per tracked chain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_gm2a import released
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_fuca1 import lipid as fucosylated
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Unmasking(Component):
    source = (
        "P17050 GO:0008456. Count active dimers in a permissive lumen. "
        "Use saturable hydrolysis so excess cargo queues at finite enzyme "
        "abundance. Assume 1 U half-load and 1/T maximum per dimer for "
        "comparison with GALK2 over 4 T. No calibration to artificial substrates."
    )
    enzyme: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    free_sugar: Stock = reads_amount(U)
    # RHEA:48212, PMID 9741689: the same dimers cleave the terminal
    # alpha-GalNAc of a blood-group A neolactoside, leaving the
    # fucosylated chain. One terminal cut per chain, as for the
    # glycopeptides. Both substrates share the 1 U half-load and the
    # 1/T maximum per dimer, which is an assumed equality: no relative
    # specificity was taken from the entry. They now queue together in
    # one denominator, so the dimers are not counted twice.
    lipid: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.0001, 10000))
    _share = capacity * enzyme / (capped + lipid + half)
    cut = cycle(
        rate=_share * capped,
        per_cycle=[spend(1, capped), form(1, exposed), form(1, free_sugar)],
        publish_extent=True,
    )
    cut_lipid = cycle(
        rate=_share * lipid,
        per_cycle=[spend(1, lipid), form(1, stripped), form(1, free_sugar)],
        publish_extent=True,
    )


enzyme = cell.stock(lysosome, "active_naga_dimers", U)
capped = cell.stock(lysosome, "alpha_galnac_glycopeptides", U)
exposed = cell.stock(lysosome, "naga_exposed_glycopeptides", U)
lipid = cell.stock(lysosome, "blood_group_a_neolactoside", U)
# The cut chain is the IV(2)-alpha-Fuc-nLc4Cer of l09_fuca1, which owns that
# stock, its start and the fucose removal that follows. The d18:1 and d18:0
# bases of RHEA:48212 and RHEA:49304 are pooled in this one cohort.
unmask = Unmasking(enzyme=enzyme, capped=capped, exposed=exposed, free_sugar=released,
                   lipid=lipid, stripped=fucosylated)
parts: tuple[Component, ...] = (
    unmask,
    synthesis(enzyme, 0.1 * U / T, source="Assume mature dimer delivery balances loss at 1 U."),
    degradation(enzyme, 0.1 / T, source="Borrow the assumed 10 T Hex B lifetime."),
)
# Finite illustrative pulse. Capped plus exposed remains constant, and so
# does the neolactoside cohort, whose cut form is counted in l09_fuca1 and
# its own products. Each cut chain of either
# kind adds one GalNAc to the common salvage pathway. The lipid cohort is
# absent by default, so the earlier comparison is unchanged.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, capped: 0.25 * U, exposed: 0 * U, lipid: 0 * U,
}

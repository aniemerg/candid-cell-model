"""Q969N2 PIGT. Free PIGT rescues PIGK and gates the transamidase chain sets.

PMID 11483512 (Ohishi et al. 2001, EMBO J; mouse F9 knockout cells):
PIG-T and PIG-S sit in one complex with GAA1 and GPI8, and PIG-T
maintains it by stabilizing GAA1 and GPI8. PMID 12582175 (Ohishi et al.
2003, J Biol Chem): conserved cysteines of PIG-T and GPI8 (PIGK) form an
intermolecular disulfide that is not essential but is required for full
transamidase activity. Human structure doi:10.1038/s41594-022-00726-6
gives one of each chain.

l05_gpaa1 supplies PIGK, PIGU, PIGT and PIGS as one matched set per
GPAA1. Resolve the PIGT step in front of that set. Free PIGT meets free
PIGK and the linked pair then takes one PIGU and one PIGS to make the
existing set. Unpaired PIGK is lost five times faster than the other
chains, so the PIGT supply sets how much PIGK survives to reach GPAA1,
the assembled complex of l02_pigk and anchor attachment.

The pair stands for the disulfide-linked form. Unlinked pairs with
partial activity and the oxidant for the bond are not resolved. The
matched PIGU and PIGS allotment does not imply a two-chain intermediate.
All inputs are zero by default, like the GPAA1 split route. Compare
anchor attachment and exported GPI protein at matched PIGK, PIGU, PIGS
and GPAA1 while PIGT input varies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_gpaa1 import partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PigtPairing(Component):
    source = (
        "PMID 11483512 and 12582175. Order assumed: PIGT with PIGK first, "
        "then PIGU and PIGS. Borrow the 1/(U T) encounter that l05_gpaa1 "
        "uses for the final assembly step. Both steps are irreversible "
        "over the pulse. One PIGT is counted in the pair and then in the "
        "set."
    )
    pigt: Stock = reads_amount(U)
    pigk: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    link = cycle(rate=pairing * pigt * pigk,
                 per_cycle=[spend(1, pigt), spend(1, pigk), form(1, pair)],
                 publish_extent=True)
    complete = cycle(rate=joining * pair * rest,
                     per_cycle=[spend(1, pair), spend(1, rest), form(1, sets)],
                     publish_extent=True)


pigt, pigk, pair, rest = chains = tuple(
    cell.stock(cytosol, "er_" + name, U)
    for name in ("available_pigt", "available_pigk", "pigk_pigt_pair", "pigu_pigs_allotments")
)
parts: tuple[Component, ...] = (
    PigtPairing(pigt=pigt, pigk=pigk, pair=pair, rest=rest, sets=partners).named("l06_pigt_pairing"),
    synthesis(pigt, 0 * U / T, source="Optional ER insertion of PIGT for the split-input comparison."),
    synthesis(pigk, 0 * U / T, source="Optional ER insertion of PIGK for the split-input comparison."),
    degradation(pigt, 0.1 / T, source="Borrow the 10 T lifetime l02_pigk uses for the complex."),
    degradation(
        pigk, 0.5 / T,
        source=(
            "PMID 11483512: GPI8 is reduced without PIG-T. Magnitude not "
            "transcribed. Assumed 2 T lifetime while unpaired, five times "
            "shorter than the pair."
        ),
    ),
    degradation(pair, 0.1 / T, source="Assumed 10 T lifetime once linked to PIGT."),
    degradation(rest, 0.1 / T, source="Assumed 10 T lifetime of the PIGU and PIGS allotment."),
    *(Access(pool=stock).named(stock.key.replace(".", "_") + "_access") for stock in chains),
)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in chains}

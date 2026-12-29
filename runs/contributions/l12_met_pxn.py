"""OmniPath P14210 to P49023 is an indirect association. HGF
is the ligand. PMID 16782899 supports phospho-MET recruitment of
FAK. PMC4422366 discusses HGF-responsive paxillin phosphorylation
and FAK/Src targeting of Y31 and Y118 at adhesions. Test this relay
for adherent cells. Use the existing unordered one- and two-mark
cohort without assigning an HGF-specific site or a direct MET transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_parva_pxn import pxn
from runs.contributions.l10_ptk6 import single, double
from runs.contributions.l10_srpx2 import marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdhesionRelay(Component):
    source = (
        "Rapid dilute recruitment to surface phospho-MET, assumed "
        "1 U half-scale and loss of access on receptor internalization. "
        "Count competent FAK/Src units. Borrow PTK6 per-site rate and "
        "assume both routes can finish the same single-site intermediate. "
        "Allow two such requests per T. l10_ptk6 handles CRK binding."
    )
    enzyme: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    once: Stock = reads_amount(U)
    twice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(once, capacity=limit * once, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _rate = activity * enzyme * receptor * atp / (half + receptor)
    first = cycle(rate=2 * _rate * free, per_cycle=[move(1, free, once), move(1, atp, adp)])
    second = cycle(rate=_rate * once, per_cycle=[move(1, once, twice), move(1, atp, adp)],
                   publish_extent=True)


enzyme = cell.stock(cytosol, "met_recruitable_fak_src", U)
reaction = AdhesionRelay(enzyme=enzyme, receptor=marked, free=pxn, once=single,
                         twice=double, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0 * U / T, source="Optional adhesion kinase pulse."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T mean active residence."),
)
# Count each PXN once across IPP, free, singly marked, doubly marked and CRK states.
start: dict[Stock, Quantity] = {enzyme: 0 * U}

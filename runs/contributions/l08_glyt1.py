"""P48067-1 RHEA:70691. Human GlyT-1b in COS-7 cells (PMID
8183239). Convert the packet glycine Km 90 µM to 4.5 U at the
20 µM/U reference bath of SIT1 and GlyT2.

Use a GlyT1-positive surface cohort with the existing extracellular
coagonist. Compare GRIN1 opening and cytosolic glycine charging.
One chloride and two sodium accompany each glycine, giving one less
sodium to clear than GlyT2 for an equal amount transported.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine as outside
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def amino_acid_uptake(half: Quantity):
    """Two-Na, one-Cl neutral amino acid uptake with a substrate-specific Km."""
    class TwoSodiumUptake(Component):
        source = (
            "Borrow GlyT2 ion scales of 1 U and saturated turnover of "
            "1/T with two Na occupancies. Assume a short inward gradient "
            "and permissive voltage, excluding reversal and leak."
        )
        carrier: Stock = reads_amount(U)
        bath: Stock = reads_amount(U)
        inside: Stock = reads_amount(U)
        no: Stock = reads_amount(U)
        ni: Stock = reads_amount(U)
        co: Stock = reads_amount(U)
        ci: Stock = reads_amount(U)
        km = parameter(half, within=(0.001, 1000))
        turnover = parameter(1 / T, nonnegative=True)
        _na = no / (no + 1 * U)
        _ions = _na * _na * co / (co + 1 * U)
        uptake = cycle(rate=turnover * carrier * _ions * bath / (bath + km),
                       per_cycle=[move(1, bath, inside), move(2, no, ni), move(1, co, ci)],
                       publish_extent=True)


    return TwoSodiumUptake


GlyTOneB = amino_acid_uptake(4.5 * U)
carrier = cell.stock(cytosol, "surface_glyt1b", U)
route = GlyTOneB(carrier=carrier, bath=outside, inside=glycine, no=sodium_out, ni=sodium_in,
                 co=chloride_out, ci=chloride_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="No renewal during the optional uptake pulse."),
    degradation(carrier, 0.1 / T, source="Borrow TauT 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}

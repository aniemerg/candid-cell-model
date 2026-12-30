"""Lysosomal glutamine can reach the same QARS1 pool as surface uptake.

R03 Q9NVC3 rows 715933, 715939 and 715942 (IDA). PMID 28416685,
lysosomal flux measurements, supports glutamine export activated by an
acidic lumen. Use exchangeable proton equivalents from l08_zinc as a
saturable proxy for acidity, with fixed cytosolic conditions. No direct
pH calibration or proton transfer inferred. Assume one sodium per
glutamine following GO:0140902 and outward drive for a finite pulse.
Asparagine competition, voltage and reverse transport are unresolved.

For an optional elongation cohort redistribute translation.free into
waiting. One glutamine precedes the shared Q-sensitive decoding step.
The Q in that step denotes queuosine on a different tRNA. Account for
incorporated glutamine by delivery extent. No additional ribosomes start
in this cohort by default.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l05_snat1 as gln, l06_queuine as decoding, l08_zinc as lys, l10_nak
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysosomalGlutamine(Component):
    source = (
        "Q9NVC3 GO:0140902 and PMID 28416685. Assume low substrate "
        "occupancy and half activation at half the starting proton stock. "
        "At 1 U each of transporter and sodium, 2 U protons, use 0.5/T "
        "effective efflux, slower than reference QARS1 charging."
    )
    transporter: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cytoplasm: Stock = reads_amount(U)
    na_lumen: Stock = reads_amount(U)
    na_cytoplasm: Stock = reads_amount(U)
    reference = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(0.75 / (U * U * T), nonnegative=True)
    export = cycle(
        rate=activity * transporter * lumen * na_lumen * acid / (acid + reference),
        per_cycle=[move(1, lumen, cytoplasm), move(1, na_lumen, na_cytoplasm)],
        publish_extent=True,
    )


class GlnIncorporation(Component):
    source = (
        "P47897 catalytic product from l05_snat1. Assume a single limiting "
        "Gln step with rapid elongation factor recycling, implicit GTP and "
        "1/T advancement at 0.5 U charged tRNA as in l06_wars1."
    )
    waiting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    transfer = parameter(2 / (U * T), nonnegative=True)
    deliver = cycle(
        rate=transfer * waiting * charged,
        per_cycle=[spend(1, waiting), spend(1, charged), form(1, empty), form(1, engaged)],
        publish_extent=True,
    )


active = cell.stock(lys.lysosome, "active_snat7", U)
sodium = cell.stock(lys.lysosome, "sodium", U)
lumen = cell.stock(lys.lysosome, "glutamine", U)
waiting = cell.stock(cytosol, "glutamine_waiting_80s", U)
transport = LysosomalGlutamine(
    transporter=active, acid=lys.acid, lumen=lumen, cytoplasm=gln.glutamine,
    na_lumen=sodium, na_cytoplasm=l10_nak.sodium_in,
)
elongation = GlnIncorporation(
    waiting=waiting, charged=gln.charged, empty=gln.trna, engaged=decoding.engaged,
)
supply = synthesis(active, 0.1 * U / T, source="Synthetic delivery matching SNAT1 turnover.")
loss = degradation(active, 0.1 / T, source="Assume a 10 T lifetime at the lysosomal membrane.")
parts: tuple[Component, ...] = (
    transport, elongation, supply, loss,
    # SNAT7 here and SLC38A9 in l09_slc38a9_gln both export from it.
    Access(pool=lumen).named("l09_lysosomal_glutamine_access"),
)
# Synthetic sodium reserve. Track an explicitly supplied lysosomal digest.
start: dict[Stock, Quantity] = {active: 1 * U, sodium: 1 * U, lumen: 0 * U, waiting: 0 * U}

parts = (*parts, *shared_draws(active, sodium))

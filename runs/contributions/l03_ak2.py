"""P54819 RHEA:12973. PMID 32815200 human AK2 is a disulfide
relay client. Track a committed incoming cohort on the IMS face,
indexed under matrix like CHCHD4. Rapid equilibration of adenylates
across outer membrane connects AK2 to the cytosolic pools and ANT.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class IMSBuffer(Component):
    source = (
        "Assume one disulfide per successful maturation and borrow "
        "TIM9 unit capture rate. Use AK1 0.3/T scale, buffered Mg "
        "and reversible shared denominator with illustrative unit "
        "midpoints. No dAMP transfer or matrix nucleotide exchange."
    )
    incoming: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    folding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.3 / T, nonnegative=True)
    mature = cycle(
        rate=folding * incoming * oxidant,
        per_cycle=[move(1, incoming, active), move(1, oxidant, reduced)], publish_extent=True,
    )
    _scale = turnover * active / ((1 * U + mono) * (1 * U + tri) + di * di)
    buffer = cycle(
        rate=_scale * mono * tri,
        per_cycle=[spend(1, mono), spend(1, tri), form(2, di)], publish_extent=True,
    )
    restore = cycle(
        rate=_scale * di * di,
        per_cycle=[spend(2, di), form(1, tri), form(1, mono)], publish_extent=True,
    )


incoming = cell.stock(matrix, "ims_reduced_ak2", U)
active = cell.stock(matrix, "ims_active_ak2", U)
route = IMSBuffer(incoming=incoming, active=active, oxidant=oxidized, reduced=reduced,
                  mono=amp, di=adp_c, tri=atp_c)
# PMID 29449567 row 156 nondividing human hepatocyte half-lives
# 194.375 and 184.09 h. Assume mature protein follows total at 10 min/T.
loss = 0.693147 / (189.2325 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=oxidized).named("ims_mia40_access"),
    degradation(active, loss, source="Mature AK2 hepatocyte proxy after import pulse."),
)
# Add reduced AK2 at fixed TIM9 input. Compare available Tim slots
# and ADP supply to ANT. AMP + ADP + ATP is unchanged by exchange.
start: dict[Stock, Quantity] = {incoming: 0 * U, active: 0 * U}

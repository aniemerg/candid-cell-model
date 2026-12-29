"""O75355. ENTPD3 competes with P2X and supplies extracellular AMP.

PMC2096530, comparative human membrane enzyme measurements in COS-7
extracts. Apparent ATP and ADP Km 75 and 31 micromolar become 0.075
and 0.031 U on the CD73 1 mM/U scale. Borrow the ADP/ATP maximum
rate ratio 0.18/0.79 from the same preparation. Count accessible ADP
between cuts, with either cut also available to ENTPD2 and ENTPD8.
Conserve adenine and release one external phosphate at each step.
MAR04290. With ITP input compare P2X access to ATP and ENT1
inosine uptake. Count three Pi per ITP reaching inosine via CD73.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l10_nt5e import amp, imp
from runs.contributions.l11_entpd2 import adp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EctoNtpdaseThree(Component):
    source = (
        "Assume mutually exclusive binding during a purine-only pulse. "
        "Buffer divalent ions, water and protons. Borrow ENTPD2 maximal "
        "ATP turnover 1/T without converting extract activity to T."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    itp: Stock = reads_amount(U)
    idp: Stock = reads_amount(U)
    imp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    relative = parameter(0.18 / 0.79, nonnegative=True)
    _a = tri / (0.075 * U)
    _b = di / (0.031 * U)
    # Assume comparable ITP and IDP access and turnover to ATP
    # and ADP respectively for this broader purine pulse.
    _i = itp / (0.075 * U)
    _j = idp / (0.031 * U)
    _scale = turnover * enzyme / (1 + _a + _b + _i + _j)
    split_itp = cycle(rate=_scale * _i,
                      per_cycle=[move(1, itp, idp), form(1, pi)], publish_extent=True)
    split_idp = cycle(rate=relative * _scale * _j,
                      per_cycle=[move(1, idp, imp), form(1, pi)], publish_extent=True)
    first = cycle(rate=_scale * _a,
                  per_cycle=[move(1, tri, di), form(1, pi)], publish_extent=True)
    second = cycle(rate=relative * _scale * _b,
                   per_cycle=[move(1, di, mono), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "surface_entpd3", U)
itp = cell.stock(cytosol, "itp_outside", U)
idp = cell.stock(cytosol, "idp_outside", U)
parts: tuple[Component, ...] = (
    EctoNtpdaseThree(enzyme=active, tri=atp, di=adp, mono=amp, pi=phosphate,
                     itp=itp, idp=idp, imp=imp),
    synthesis(active, 0 * U / T, source="Optional ENTPD3 pulse."),
    degradation(active, 0.1 / T, source="Borrow ENTPD2 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, itp: 0 * U, idp: 0 * U}

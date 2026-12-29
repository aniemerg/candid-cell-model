"""O43868 RHEA:69927. PMID 10087507 supports human CNT2-mediated
Na-dependent purine nucleoside uptake. Select apicolateral adenosine
and 1:1 sodium coupling. MAR05129 adds guanosine
based on PMID 18635603, transport in cultured human hepatocytes.
Compare PNP substrate at matched bath guanosine with and without
adenosine. Net sodium gain from CNT2 equals the sum of the
net nucleoside transfers. Count CNT3 separately.

MAR05041. PMID 33910126 human CNT2 in COS-7 cells, apparent
dGuo uptake Km 54.9 µM. Use 1 mM/U as for ENT1 with equal face
affinities and maximal turnover. Compare PNP and DCK use at equal
external dGuo as guanosine varies. Each dGuo carries one Na and
retains its deoxyribose during transport.

MAR06353. PMID 12893280 recombinant hCNT2 gives apparent
inosine Km 12.8 µM. Use that occupancy scale on both faces and
the existing CNT2 turnover. Compare PNP phosphorolysis and ENT2
exchange as ADA2 releases extracellular inosine. Track purine
through hypoxanthine and count each net CNT2 entry against
one Na, excluding sodium-independent ENT flux.

MAR06354. Select CNT2 from GEM. Assume the deoxypurine
midpoint and coupled sodium dependence used for dGuo in this
comparison. No measured dIno affinity implied. Compare dIno
phosphorolysis after ADA1 deamination as extracellular inosine
varies. Keep deoxyribose separate from ribose despite common
hypoxanthine delivery and count one Na per net dIno entry.

Compare ADK activation flux and extracellular ADA2 turnover at fixed
CD73 delivery with and without CNT2. One Na and one adenosine enter
per forward cycle and leave together in reverse. ENT1 can return the
adenosine without returning Na. Free adenosine shares are in l08_ent1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_ada1 import di
from runs.contributions.l10_pnp_dg import dg
from runs.contributions.l01_pnp import guanosine
from runs.contributions.l09_ada2 import inside as ino, outside as ino_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_ent1 import cyt, adenosine
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cnt2(Component):
    source = (
        "Competitive uptake at equal volumes and zero voltage. Net "
        "demand vanishes at equal sodium-adenosine products. Match "
        "ENT1 dilute hazard of 1/T at unit carrier and 3 U sodium "
        "in the dilute limit. Assume 1 U for Ado and Guo."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    io: Stock = reads_amount(U)
    ii: Stock = reads_amount(U)
    ino_half = parameter(0.0128 * U, within=(0.001, 1000))
    do: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    kd = parameter(0.0549 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (3 * U * U * T), nonnegative=True)
    _weight = half / kd
    _ino = half / ino_half
    _rate = activity * carrier * half / (
        half + ao + ai + go + gi + _weight * (outer + inner + do + di) + _ino * (io + ii)
    )
    inosine_in = cycle(rate=_rate * _ino * no * io,
                       per_cycle=[move(1, no, ni), move(1, io, ii)], publish_extent=True)
    inosine_out = cycle(rate=_rate * _ino * ni * ii,
                        per_cycle=[move(1, ni, no), move(1, ii, io)], publish_extent=True)
    di_in = cycle(rate=_rate * _weight * no * do,
                  per_cycle=[move(1, no, ni), move(1, do, di)], publish_extent=True)
    di_out = cycle(rate=_rate * _weight * ni * di,
                   per_cycle=[move(1, ni, no), move(1, di, do)], publish_extent=True)
    dg_in = cycle(rate=_rate * _weight * no * outer,
                  per_cycle=[move(1, no, ni), move(1, outer, inner)], publish_extent=True)
    dg_out = cycle(rate=_rate * _weight * ni * inner,
                   per_cycle=[move(1, ni, no), move(1, inner, outer)], publish_extent=True)
    guanosine_in = cycle(rate=_rate * no * go,
                         per_cycle=[move(1, no, ni), move(1, go, gi)], publish_extent=True)
    guanosine_out = cycle(rate=_rate * ni * gi,
                          per_cycle=[move(1, ni, no), move(1, gi, go)], publish_extent=True)
    enter = cycle(rate=_rate * no * ao,
                  per_cycle=[move(1, no, ni), move(1, ao, ai)], publish_extent=True)
    leave = cycle(rate=_rate * ni * ai,
                  per_cycle=[move(1, ni, no), move(1, ai, ao)], publish_extent=True)


carrier = cell.stock(cytosol, "apicolateral_cnt2", U)
bath = cell.stock(cytosol, "outside_guanosine", U)
di_out = cell.stock(cytosol, "outside_deoxyinosine", U)
deoxy = cell.stock(cytosol, "outside_deoxyguanosine", U)
route = Cnt2(carrier=carrier, no=sodium_out, ni=sodium_in, ao=adenosine, ai=cyt,
             go=bath, gi=guanosine, outer=deoxy, inner=dg, io=ino_out, ii=ino, do=di_out, di=di)
parts: tuple[Component, ...] = (
    Access(pool=di).named("cytosolic_deoxyinosine_access"),
    route, Access(pool=guanosine).named("cytosolic_guanosine_access"),
    synthesis(carrier, 0 * U / T, source="Optional epithelial surface pulse."),
    degradation(carrier, 0.05 / T, source="Borrow ENT1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, bath: 0 * U, deoxy: 0 * U, di_out: 0 * U}

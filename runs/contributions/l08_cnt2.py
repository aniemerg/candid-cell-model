"""O43868 RHEA:69927. PMID 10087507 supports human CNT2-mediated
Na-dependent purine nucleoside uptake. Select apicolateral adenosine
and 1:1 sodium coupling. MAR05129 adds guanosine
based on PMID 18635603, transport in cultured human hepatocytes.
Compare PNP substrate at matched bath guanosine with and without
adenosine. Net sodium gain from CNT2 equals the sum of the two
net nucleoside transfers. Proton-only CNT3 uptake is excluded.

Compare ADK activation flux and extracellular ADA2 turnover at fixed
CD73 delivery with and without CNT2. One Na and one adenosine enter
per forward cycle and leave together in reverse. ENT1 can return the
adenosine without returning Na. Free adenosine shares are in l08_ent1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pnp import guanosine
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
        "in the dilute limit. Assume equal 1 U occupancy scales."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (3 * U * U * T), nonnegative=True)
    _rate = activity * carrier * half / (half + ao + ai + go + gi)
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
route = Cnt2(carrier=carrier, no=sodium_out, ni=sodium_in, ao=adenosine, ai=cyt,
             go=bath, gi=guanosine)
parts: tuple[Component, ...] = (
    route, Access(pool=guanosine).named("cytosolic_guanosine_access"),
    synthesis(carrier, 0 * U / T, source="Optional epithelial surface pulse."),
    degradation(carrier, 0.05 / T, source="Borrow ENT1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, bath: 0 * U}

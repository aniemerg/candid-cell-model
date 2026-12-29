"""Compare phospho-RAB7A recruitment at matched endosomal LRRK1.

Keep centrosomal l12_lrrk1 separate. Include marked in GTP-RAB7A
and phosphate balances. Follow l12_rilp inward traffic and free
dynein. Compare association at 0.5 (neutral) and 1 (enhanced) with
equal scaffold. Marked Rab is held outside MCC progression and GAP
reset until dephosphorylated, a short-pulse approximation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_mcc import gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.contributions.l11_ppm1h import enzyme
from runs.contributions.l12_rilp import scaffold, engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomalRecruitment(Component):
    source = (
        "Q38SD2 RHEA:17989. PMID 31085713 endosomal LRRK1 acts on "
        "GTP-Rab7A and promotes RILP interaction. PMC7886321 supports "
        "PPM1H reversal. Default to neutral recruitment as enhancement "
        "may be context dependent. Borrow l12_rilp cue approximation "
        "without Rab sequestration. Share scaffold above two pools/T. "
        "Match PPM1H removal with 1/T unit-input kinase turnover."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    association = parameter(0.5 / (U * U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * rab * atp,
                 per_cycle=[move(1, rab, marked), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=removal * phosphatase * marked,
                    per_cycle=[move(1, marked, rab), form(1, pi)], publish_extent=True)
    recruit = cycle(rate=association * marked * scaffold * motor * adaptor,
                    per_cycle=[move(1, scaffold, engaged), spend(1, motor), spend(1, adaptor)],
                    publish_extent=True)


active = cell.stock(cytosol, "endosomal_active_lrrk1", U)
marked = cell.stock(cytosol, "endosomal_rab7a_gtp_ps72", U)
route = EndosomalRecruitment(kinase=active, phosphatase=enzyme, rab=gtp, marked=marked,
                             scaffold=scaffold, motor=dynein, adaptor=dynactin, engaged=engaged,
                             atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional endosomal kinase pulse.")
loss = degradation(active, 0.1 / T, source="Borrow PPM1H 10 T mean lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}

"""Add an active HRI cohort to the existing spent eIF2 pool.

The phospho and inhibited states each retain one eIF2, only inhibited
retains supplemental eIF2B. The basal exchange route cannot use either.
Compare recovery at fixed initial eIF2 with and without released PP1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_gower import heme
from runs.contributions.l05_exchange import spent
from runs.contributions.l09_pp1 import released
from runs.contributions.l10_cyclase import eif2b
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HemeResponsiveKinase(Component):
    source = (
        "Q9BQI3 row 647319 IDA, GO:0020037 heme binding. Assume heme "
        "inhibits active HRI with negligible heme depletion and an "
        "illustrative 1 U midpoint. Restrict phosphorylation to GDP-bound "
        "eIF2. PMC6601628 cryo-EM supports inhibitory binding to eIF2B. "
        "Represent a single occupied inhibitory contact per unavailable "
        "exchange unit. Assume released PP1 can recruit abundant targeting "
        "partners to restore unbound substrate. Use 1 T at unit partners "
        "as for basal eIF2 recycling and 2 T inhibitor residence."
    )
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    exchange: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(exchange, capacity=limit * exchange, grant=proportional)
    allocation = share(phospho, capacity=limit * phospho, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * substrate * atp * (1 * U) / (signal + 1 * U),
        per_cycle=[spend(1, substrate), spend(1, atp), form(1, phospho), form(1, adp)],
        publish_extent=True,
    )
    inhibit = cycle(rate=association * exchange * phospho,
                    per_cycle=[spend(1, exchange), spend(1, phospho), form(1, inhibited)])
    restore = cycle(rate=release * inhibited,
                    per_cycle=[spend(1, inhibited), form(1, exchange), form(1, phospho)])
    erase = cycle(rate=hydrolysis * phosphatase * phospho,
                  per_cycle=[spend(1, phospho), form(1, substrate), form(1, phosphate)])


hri = cell.stock(cytosol, "active_eif2ak1", U)
phospho = cell.stock(cytosol, "phospho_eif2_gdp", U)
inhibited = cell.stock(cytosol, "phospho_eif2_eif2b", U)
response = HemeResponsiveKinase(kinase=hri, signal=heme, atp=atp_c, adp=adp_c,
                                substrate=spent, phospho=phospho, exchange=eif2b,
                                inhibited=inhibited, phosphatase=released, phosphate=phosphate_c)
supply = synthesis(hri, 0 * U / T, source="Pulse only, no sustained induction by default.")
loss = degradation(hri, 0.1 / T, source="Assume 10 T active lifetime.")
parts: tuple[Component, ...] = (response, supply, loss)
start: dict[Stock, Quantity] = {hri: 0 * U, phospho: 0 * U, inhibited: 0 * U}

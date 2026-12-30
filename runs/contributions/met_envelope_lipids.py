"""Finite lateral access of nuclear PLCXD2 to ER membrane lipids.

Q0VAA5, PMID 22732399, RHEA:43484 support the enzyme reaction.
Exchange kinetics are a separate assumption. Give the nuclear
membrane 0.1 times the accessible ER lipid capacity, with symmetric
activity per accessible area. Assume passive lateral equilibration,
no energy charge and no direct change of leaflet in transit. The
receiving ER DAG is the same effective pool used by CEPT1. Assume
its leaflet accessibility is rapid compared with envelope exchange.
No transfer between organelles via soluble lipid carriers is implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_pitpna import er_pi
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pigg import dag as er_dag
from runs.nuclear_inventory import cell, nucleus


class EnvelopeExchange(Component):
    source = (
        "Assume 0.01/T entry and 0.1/T return. Exchange conserves "
        "each intact membrane lipid across the two accessible areas."
    )
    bulk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    entry = parameter(0.01 / T, nonnegative=True)
    leave = parameter(0.1 / T, nonnegative=True)
    enter = flow(source=bulk, target=local, rate=entry * bulk)
    return_to_er = flow(source=local, target=bulk, rate=leave * local)


pi_local = cell.stock(nucleus, "envelope_pi", U)
dag_local = cell.stock(nucleus, "envelope_dag", U)
parts: tuple[Component, ...] = (
    EnvelopeExchange(bulk=er_pi, local=pi_local).named("met_envelope_pi_exchange"),
    EnvelopeExchange(bulk=er_dag, local=dag_local).named("met_envelope_dag_exchange"),
    Access(pool=pi_local).named("met_envelope_pi_access"),
)
start: dict[Stock, Quantity] = {pi_local: 0 * U, dag_local: 0 * U}

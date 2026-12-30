"""Q5MNZ6. Vary free WIPI3 at equal FIP200 synthesis. Compare ULK
assembly and PI3P available to MTMR3 and cargo clustering. Count one
PI3P and one WIPI3 in both membrane states and a FIP200 dimer in
the ternary state. Do not infer direct kinase or phosphatase activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_pi3p import pi3p
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ulk import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class WipiScaffold(Component):
    source = (
        "PMID 28561066 mammalian WIPI3 PI3P binding and association "
        "with FIP200 at nascent autophagosomes. Assume one effective "
        "patch lipid per scaffold and transient use of a dimer from "
        "outside ULK assemblies. Association need not be direct. "
        "Borrow WIPI2 1/(U T) capture and 0.5/T release for both "
        "encounters. Occupancy alone limits access during residence."
    )
    adaptor: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * adaptor * lipid,
                 per_cycle=[move(1, adaptor, docked), spend(1, lipid)])
    leave = cycle(rate=off * docked, per_cycle=[move(1, docked, adaptor), form(1, lipid)])
    recruit = cycle(rate=binding * docked * partner,
                    per_cycle=[move(1, docked, assembled), spend(1, partner)], publish_extent=True)
    release = cycle(rate=off * assembled, per_cycle=[move(1, assembled, docked), form(1, partner)])


free, docked, bound = (
    cell.stock(cytosol, name, U) for name in
    ("free_wdr45b", "patch_pi3p_wdr45b", "patch_pi3p_wdr45b_fip200_dimer")
)
parts: tuple[Component, ...] = (
    WipiScaffold(adaptor=free, lipid=pi3p, docked=docked, partner=dimer, assembled=bound),
    Access(pool=free).named("free_wdr45b_access"),
    Access(pool=docked).named("patch_wdr45b_access"),
    synthesis(free, 0 * U / T, source="Optional WIPI3 pulse only."),
    degradation(free, 0.1 / T, source="Borrow free FIP200 10 T residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, bound)}


# WDR45B (UniProt Q5MNZ6, GO:0032266) supplies the cytosol pool read by WipiScaffold.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "WDR45B", free, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

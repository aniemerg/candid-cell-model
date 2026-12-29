"""Hepatic PPARalpha recruits NCoR after PIAS4 modification.

Compare PDK4 delivery and PDC phosphorylation at matched receptor and
variable NCoR. Both modified states retain one SUMO1. Only the repressed
state holds NCoR. Follow a closed receptor and corepressor cohort before
editing and renewal. The existing basal PDK4 flux is preserved.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, move, parameter, reads_amount, reads_flow
from runs.contributions.l03_pdk4 import supply
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_pias4 import active as pias4
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class PparaResponse(Component):
    source = (
        "Reactome R-HSA-4341070. PMC2825392 HuH-7 data support "
        "PIASy-dependent repression of PDK4 and SUMO1-dependent NCoR "
        "recruitment. Select unmodified active PIAS4, one effective tag "
        "and l10_pias1 unit transfer kinetics. Assume rapid expression "
        "and import, with maximal unmasked PPARalpha induction equal "
        "to basal PDK4 supply at saturation and 1 U midpoint."
    )
    ligase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    delivery: Flow = reads_flow(U / T)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * receptor * donor,
                per_cycle=[move(1, receptor, marked), move(1, donor, spent)],
                publish_extent=True)
    _available = receptor + marked
    induce = control(target=delivery, replace=delivery.baseline *
                     (1 + _available / (1 * U + _available)))


class PparaMask(NucleosomeContact):
    source = "PMC2825392. Assume one NCOR1 per marked receptor and 2 T residence."


receptor = cell.stock(nucleus, "responsive_ppara", U)
marked = cell.stock(nucleus, "sumo1_ppara", U)
ncor = cell.stock(nucleus, "available_ncor1", U)
repressed = cell.stock(nucleus, "sumo1_ppara_ncor1", U)
response = PparaResponse(ligase=pias4, receptor=receptor, marked=marked,
                         donor=charged, spent=free, delivery=supply.produce)
mask = PparaMask(reader=ncor, free=marked, bound=repressed)
parts: tuple[Component, ...] = (
    response, mask,
    # Ligand-dependent corepressor release in l08_fabp1_nuclear draws on
    # the repressed receptor alongside this contact's own detachment.
    Access(pool=repressed).named("sumo1_ppara_ncor1_access"),
    # Free NCOR1 is shared widely: the mask here, l07_setd5,
    # l04_rbpj_ncor, l04_nicd1_import, l07_nr1d1, l07_thap7,
    # l07_runx1t1, l04_abca1_ppara, l04b_skil_ncor_smad and the
    # heterodimer contact in l05b_ppara_corepressor all spend it, so it
    # needs one ceiling, declared with the stock.
    Access(pool=ncor).named("available_ncor1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, marked, ncor, repressed)}

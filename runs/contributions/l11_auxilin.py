"""Auxilin-dependent uncoating of a productive EPN3 pit cohort.

The existing EPN3 uncoating step represents reversible pit disassembly.
Here scission commits a pit to a separate HSPA8-ATP intermediate. Its
lifetime withholds chaperone from LAMP2A and clathrin from AP1B. Count
bound once in EPN3, lipid, clathrin, HSPA8, auxilin and adenylate totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_epn3 import coated, membrane
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AuxilinRecruitment(Component):
    source = (
        "R-HSA-8868660, PMID 9045625 ATP-dependent auxilin-Hsc70 "
        "interaction and stimulated ATPase in vitro. Assume the neuronal "
        "DNAJC6 context, rapid ATP loading, permissive scission machinery "
        "and one representative HSPA8 cycle per coat unit, not a whole "
        "vesicle ATP cost. At 0.25 U HSPA8 and unit ATP and auxilin "
        "match the 0.5/T pit disassembly hazard. Assume 1 T to release "
        "ADP and coat, folding membrane recycling into this delay. Keep "
        "EPN3 with its lipid through the return. Water buffered."
    )
    sites: Stock = reads_amount(U)
    auxilin: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    binding = parameter(2 / (U * U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * sites * auxilin * hsc * atp,
                    per_cycle=[move(1, sites, bound), spend(1, auxilin),
                               spend(1, hsc), spend(1, atp)])
    uncoat = cycle(rate=hydrolysis * bound,
                   per_cycle=[move(1, bound, recycled), form(1, coat), form(1, hsc),
                              form(1, auxilin), form(1, adp), form(1, pi)], publish_extent=True)


auxilin = cell.stock(cytosol, "free_dnajc6", U)
bound = cell.stock(cytosol, "epn3_coated_vesicle_dnajc6_hspa8_atp", U)
route = AuxilinRecruitment(sites=coated, auxilin=auxilin, hsc=hspa8, atp=atp_c, bound=bound,
                           adp=adp_c, pi=phosphate_c, coat=lattice, recycled=membrane)
supply = synthesis(auxilin, 0 * U / T, source="Optional DNAJC6 pulse with EPN3.")
loss = degradation(auxilin, 0.05 / T, source="Borrow free HSPA8 lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {auxilin: 0 * U, bound: 0 * U}

"""Compare EPN3 coat return with and without neuronal DNM1.

Count detached vesicles with EPN3, lipid and clathrin until DNAJC6
recruits HSPA8. Follow free endophilin and AP1B clathrin availability.
One effective GTP cycle precedes a separate HSPA8 ATP cycle.
Add primed to vesicle, EPN3, clathrin, lipid and DNAJC6 balances.
Lower HSPA8 can now retain DNAJC6 on detached coats and delay
uncoating of the competing l11_auxilin cohort.
Count captured in the same balances plus ATP and HSPA8. Count held
only in HSPA8, ADP and clathrin. Compare AP1B lattice use when
varying exchange factor at fixed HSPA8.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_auxilin import auxilin
from runs.contributions.l11_epn3 import membrane
from runs.contributions.l11_sh3gl3 import occupied, pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuronalScission(Component):
    source = (
        "Q05193 RHEA:19669. Nat Cell Biol 1:119 (1999) supports dynamin-dependent "
        "coated vesicle formation in permeabilized cells. Extrapolate "
        "endophilin involvement to the mixed SH3GL3 pair on a neuronal "
        "patch. Assume one effective DNM1 team and one representative "
        "GTP per coat equivalent, independent of podocyte dynamin. "
        "R-HSA-8868659 PMID 11470803 supports direct DNAJC6 binding "
        "to clathrin. Select a single available site per coat unit, "
        "omitting additional AP2 contacts. Use EPN3 1 T encounter, "
        "2 T residence. Assume 0.5/T HSPA8 capture at 0.25 U HSPA8 "
        "and unit ATP as in l11_auxilin. Share above two pools/T. "
        "Buffered water, immediate endophilin release. Use the existing "
        "lattice without inferring vesicle counts from hepatocyte totals."
    )
    team: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pit, capacity=limit * pit, grant=proportional)
    factor_access = share(factor, capacity=limit * factor, grant=proportional)
    exits = share(primed, capacity=limit * primed, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(2 / (U * U * T), nonnegative=True)
    detach = cycle(rate=activity * team * pit * donor,
                   per_cycle=[move(1, pit, vesicle), form(1, released), move(1, donor, spent), form(1, pi)],
                   publish_extent=True)
    recruit = cycle(rate=binding * vesicle * factor,
                    per_cycle=[move(1, vesicle, primed), spend(1, factor)], publish_extent=True)
    leave = cycle(rate=release * primed, per_cycle=[move(1, primed, vesicle), form(1, factor)])
    capture = cycle(rate=recruitment * primed * chaperone * atp,
                    per_cycle=[move(1, primed, complex), spend(1, chaperone), spend(1, atp)],
                    publish_extent=True)


class ClathrinRecovery(Component):
    source = (
        "R-HSA-8868658 PMID 10722678 Hsc70-ADP coat complex and "
        "PMID 23637191 nucleotide exchange promotes clathrin reuse. "
        "Keep one representative HSPA8 and ADP per stripped coat. "
        "Use effective Hsp110 activity with a basal exchange route. "
        "Assume ATP binding at 1 U half-response and rapid return "
        "of this exchange ATP intact to the bulk pool. Hydrolysis "
        "only on stripping at 1/T as for DNAJC6. Assume exchange "
        "at 0.25/T basal plus 1/T at unit factor under saturating ATP."
    )
    loaded: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    auxilin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    nef: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / T, nonnegative=True)
    basal = parameter(0.25 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    strip = cycle(rate=hydrolysis * loaded,
                  per_cycle=[move(1, loaded, held), form(1, recycled), form(1, auxilin), form(1, pi)],
                  publish_extent=True)
    recover = cycle(rate=(basal + exchange * nef) * held * atp / (1 * U + atp),
                    per_cycle=[move(1, held, coat), form(1, hsc), form(1, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_dnm1_teams", U)
detached = cell.stock(cytosol, "dnm1_released_epn3_coat", U)
primed = cell.stock(cytosol, "dnm1_released_epn3_coat_dnajc6", U)
captured = cell.stock(cytosol, "dnm1_epn3_dnajc6_hspa8_atp", U)
held = cell.stock(cytosol, "stripped_clathrin_hspa8_adp", U)
nef = cell.stock(cytosol, "synaptic_hsp110_exchange_activity", U)
route = NeuronalScission(team=active, pit=occupied, released=pair, vesicle=detached, donor=gtp, spent=gdp,
                         pi=phosphate_c, factor=auxilin, primed=primed, chaperone=hspa8, atp=atp_c, complex=captured)
supply = synthesis(active, 0 * U / T, source="Optional neuronal scission machinery.")
loss = degradation(active, 0.05 / T, source="Borrow DNAJC6 20 T lifetime.")
parts: tuple[Component, ...] = (
    route, supply, loss,
    ClathrinRecovery(loaded=captured, recycled=membrane, auxilin=auxilin, held=held,
                     hsc=hspa8, coat=lattice, nef=nef, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(nef, 0.05 * U / T, source="Maintain one unit of exchange activity."),
    degradation(nef, 0.05 / T, source="Borrow DNAJC6 20 T residence."),
)
start: dict[Stock, Quantity] = {
    active: 0 * U, detached: 0 * U, primed: 0 * U, captured: 0 * U, held: 0 * U, nef: 1 * U,
}

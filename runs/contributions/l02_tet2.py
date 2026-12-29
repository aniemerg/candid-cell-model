"""Oxidize one accessible methyl group on unoccupied maintained CpG dyads.

Q6N021 RHEA:52636, PMID 26734843. Resolve three successive oxidation
states but leave the other cytosine methylated. Use the limiting case
that altered dyads no longer compete with the separate BDNF promoter
for MeCP2. PMC5604027 supports reduced reader engagement for neuronal
hmCG. Extending exclusion to mixed dyads is an assumption. No DNA
repair or net removal of the modified carbon during this interval.

Later change (l04_mecp2_hmc, untested): hmC:mC dyads now bind MeCP2
with a shorter residence, after PMID 23260135. Formyl and carboxyl
dyads still do not.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l07_dnmt1 import full
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CytosineOxidation(Component):
    source = (
        "PMC3495246 Tet2 in vitro initial rates for mC, hmC and fC "
        "429, 87.4 and 56.6 nM/min. Borrow ratios only in a dilute "
        "distributive approximation. Match DNMT1 0.3/T first step "
        "at unit inputs. Assume iron-loaded catalyst, buffered water "
        "and rapid nuclear exchange of oxygen and 2-oxoglutarate."
    )
    active: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    formyl: Stock = reads_amount(U)
    carboxyl: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * U * T), nonnegative=True)
    second = parameter(87.4 / 429, nonnegative=True)
    third = parameter(56.6 / 429, nonnegative=True)
    _rate = activity * active * donor * oxygen
    hydroxylate = cycle(rate=_rate * methyl,
                        per_cycle=[move(1, methyl, hydroxy), move(1, donor, acid),
                                   spend(1, oxygen), form(1, gas)], publish_extent=True)
    oxidize = cycle(rate=second * _rate * hydroxy,
                    per_cycle=[move(1, hydroxy, formyl), move(1, donor, acid),
                               spend(1, oxygen), form(1, gas)], publish_extent=True)
    complete = cycle(rate=third * _rate * formyl,
                     per_cycle=[move(1, formyl, carboxyl), move(1, donor, acid),
                                spend(1, oxygen), form(1, gas)], publish_extent=True)


active = cell.stock(nucleus, "active_tet2", U)
hydroxy = cell.stock(nucleus, "cpg_hmc_mc", U)
formyl = cell.stock(nucleus, "cpg_fc_mc", U)
carboxyl = cell.stock(nucleus, "cpg_cac_mc", U)
route = CytosineOxidation(active=active, methyl=full, hydroxy=hydroxy, formyl=formyl, carboxyl=carboxyl,
                          donor=keto, oxygen=oxygen, acid=succinate, gas=gas)
parts: tuple[Component, ...] = (
    route, RemodelerAccess(pool=full).named("maintained_cpg_access"),
    # The second oxidation and MeCP2 capture (l04_mecp2_hmc) both draw hmC dyads.
    RemodelerAccess(pool=hydroxy).named("cpg_hmc_mc_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady nuclear entry at 1 U."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime spanning the reader pulse."),
)
# Compare MeCP2 redistribution with matched maintained input and varying
# TET2. Include occupied and all three oxidized states in dyad totals.
# Hydroxy + 2*formyl + 3*carboxyl counts the oxygen and keto debits.
start: dict[Stock, Quantity] = {active: 1 * U, hydroxy: 0 * U, formyl: 0 * U, carboxyl: 0 * U}

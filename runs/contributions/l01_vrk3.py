"""Divert doubly marked ERK2 into a nuclear pThr-only cohort.

At fixed DUSP3 compare cytosolic DUSP7 turnover and residual pThr-ERK2
with and without VRK3. Count two phosphates on active ERK2 in either
compartment and one after VHR action. Stop before the remaining mark
is removed. Rapid phosphate exchange returns released Pi to cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_dusp7 import active
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class NuclearErkReset(Component):
    source = (
        "Q8IV63 and PMID 16845380, VRK3-mediated VHR activation. "
        "PMID 10224087 and PMC3449242 support ERK2 tyrosine removal. "
        "Assume activation through 1:1 association without an ATP "
        "transfer. Use 1 T binding and 2 T residence, a twofold gain "
        "over the 0.5/T unit VHR reference and 2/T allocation. Approximate "
        "ERK shuttling as symmetric 2 T transit in equal effective volumes."
    )
    bulk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    enhanced: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    substrate_access = share(bulk, capacity=ceiling * bulk, grant=proportional)
    local_access = share(local, capacity=ceiling * local, grant=proportional)
    enzyme_access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    factor_access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    transit = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.5 / (U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    enter = flow(source=bulk, target=local, rate=transit * bulk)
    leave = flow(source=local, target=bulk, rate=transit * local)
    bind = cycle(rate=association * scaffold * enzyme,
                 per_cycle=[move(1, enzyme, enhanced), spend(1, scaffold)])
    release = cycle(rate=off * enhanced,
                    per_cycle=[move(1, enhanced, enzyme), form(1, scaffold)])
    strip = cycle(rate=basal * (enzyme + gain * enhanced) * local,
                  per_cycle=[move(1, local, residual), form(1, pi)], publish_extent=True)


vrk3, vhr, enhanced, local, residual = (
    cell.stock(nucleus, name, U) for name in (
        "free_vrk3", "free_dusp3", "vrk3_dusp3", "doubly_phosphorylated_erk2", "erk2_pthr_only",
    )
)
route = NuclearErkReset(bulk=active, local=local, residual=residual, pi=phosphate_c,
                        scaffold=vrk3, enzyme=vhr, enhanced=enhanced)
parts: tuple[Component, ...] = (
    route,
    *(rule for protein in (vrk3, vhr) for rule in (
        synthesis(protein, 0 * U / T, source="Optional nuclear cohort without further input."),
        degradation(protein, 0.05 / T, source="Assume 20 T lifetime when free."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vrk3, vhr, enhanced, local, residual)}

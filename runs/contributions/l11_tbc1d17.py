"""OPTN diverts active Rab8A from receptor recycling into a GAP complex.

Compare apo-transferrin release and Rab12 delivery at matched ERC input
during an OPTN pulse. Count both complexes in OPTN and GTP-Rab8A
totals. Only ternary retains the GAP. Existing Rabin8 restores Rab8A.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l01_rab15 import waiting
from runs.contributions.l01_tfr2 import tfrc, apo
from runs.contributions.l08_rabin8 import active, resting
from runs.contributions.l09_optn_tbk1 import optn
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RecyclingTubule(Component):
    source = (
        "R-HSA-8854182 PMID 22854040 mammalian OPTN-dependent regulation "
        "of transferrin receptor trafficking by TBC1D17. Select Rab8A "
        "and a 1:1:1 ternary state. Assume free membrane Rab8A accessible "
        "to ERC tubules, OPTN and JFC1. Borrow Rab15 2 T unit exit "
        "and JFC1 1 T unit encounters and catalysis, 2 T residence and "
        "2/T access. Buffer water. Total liver Rab does not set ERC input."
    )
    rab: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    transit = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    available = share(gap, capacity=limit * gap, grant=proportional)
    choices = share(pair, capacity=limit * pair, grant=proportional)
    exits = share(ternary, capacity=limit * ternary, grant=proportional)
    bind = cycle(rate=binding * rab * adaptor, per_cycle=[move(1, rab, pair), spend(1, adaptor)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, rab), form(1, adaptor)])
    recruit = cycle(rate=binding * pair * gap,
                    per_cycle=[move(1, pair, ternary), spend(1, gap)], publish_extent=True)
    leave = cycle(rate=release * ternary, per_cycle=[move(1, ternary, pair), form(1, gap)])
    reset = cycle(rate=activity * ternary,
                  per_cycle=[move(1, ternary, inactive), form(1, pi), form(1, gap), form(1, adaptor)])
    recycle = cycle(rate=transit * rab * cargo,
                    per_cycle=[move(1, cargo, receptor), form(1, ligand)], publish_extent=True)


gap, pair, ternary = (
    cell.stock(cytosol, name, U) for name in (
        "active_tbc1d17", "optn_rab8a_gtp", "tbc1d17_optn_rab8a_gtp",
    )
)
parts: tuple[Component, ...] = (
    RecyclingTubule(rab=active, inactive=resting, adaptor=optn, pair=pair, gap=gap, ternary=ternary,
                    cargo=waiting, receptor=tfrc, ligand=apo, pi=phosphate_c),
    synthesis(gap, 0 * U / T, source="Optional TBC1D17 pulse."),
    degradation(gap, 0.1 / T, source="Borrow EPI64 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {gap: 0 * U, pair: 0 * U, ternary: 0 * U}


# TBC1D17 (UniProt Q9HA65) supplies the cytosol pool read by RecyclingTubule.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TBC1D17", gap, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

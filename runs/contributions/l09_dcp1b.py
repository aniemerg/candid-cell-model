"""Q8IZD4, RHEA:67484. PMC11530239 Fig 1C-D: either human DCP1
paralog restores reporter decay. Assume access to the ALDH2 cohort
as a comparison, without assigning specificity. DCP2 remains catalytic.
Count docked RNA in ALDH2, cap, 12-residue tail and LSM ring totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l04_dcp2 as decay
from runs.contributions.l04_aldh2_decap import capped
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternateDecapping(Component):
    source = (
        "One competent DCP1B adaptor equivalent per RNA. Borrow "
        "DCP1A recruitment 1/(U T) and common DCP2 turnover. "
        "Scaffold and oligomerization implicit. Buffer water and protons."
    )
    adaptor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=recruitment * adaptor * substrate,
                    per_cycle=[spend(1, adaptor), move(1, substrate, bound)])
    hydrolyze = cycle(rate=decay.decapping.activity * enzyme * bound,
                      per_cycle=[move(1, bound, body), form(1, cap), form(1, adaptor)],
                      publish_extent=True)


adaptor = cell.stock(cytosol, "available_dcp1b", U)
bound = cell.stock(cytosol, "dcp1b_lsm1_7_capped_aldh2", U)
parts: tuple[Component, ...] = (
    AlternateDecapping(adaptor=adaptor, substrate=capped, bound=bound, enzyme=decay.dcp2,
                       body=decay.aldh, cap=decay.cap),
    Access(pool=capped).named("lsm_capped_aldh2_access"),
    Access(pool=adaptor).named("dcp1b_access"),
    synthesis(adaptor, 0 * U / T, source="Optional alternative adaptor pulse."),
    degradation(adaptor, 0.1 / T, source="Borrow DCP2 10 T lifetime for free adaptor."),
)
start: dict[Stock, Quantity] = {adaptor: 0 * U, bound: 0 * U}


# DCP1B (UniProt Q8IZD4, RHEA:67484) supplies the cytosol pool read by AlternateDecapping.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "DCP1B", adaptor, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

"""R-HSA-9686980 and R-HSA-9686969. PMIDs 15469821 and 17187060.
Count prebound in RB1 and SKP2 even without APC/C recruitment.
Assume binding precedes APC/C contact and excludes SCF assembly. Follow the nuclear SKP2
cohort before SCF assembly. Assume rapid nuclear access of existing
competent phospho-APC/C:Cdh1 and E2 pools in late mitosis. No
additional enzyme supply. Compare p27 tagging, RB1 availability
and FBXW2 capture. Count one RB1, APC/C and SKP2 at every occupied
stage. Each retains its index in ubiquitins, tagged and busy retain
three. Hepatocyte subunit totals do not determine active APC/C.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_e2f import rb1
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fzr1 import active, charged_c, charged_s, ube2c, ube2s
from runs.contributions.l09_rnf181 import TriUbDisposal
from runs.contributions.l09_skp2 import receptor
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.nuclear_inventory import cell, nucleus


class RbPresentation(Component):
    source = (
        "Assume each encounter at unit inputs over 1 T with "
        "2 T residence before initiation. Release both partners 1 T "
        "after the third Ub. Interpret CKS1 as available in trans."
    )
    rb: Stock = reads_amount(U)
    apc: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    prebound: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    completed: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on * rb * client,
                 per_cycle=[move(1, client, prebound), spend(1, rb)])
    unbind = cycle(rate=off * prebound,
                   per_cycle=[move(1, prebound, client), form(1, rb)])
    recruit = cycle(rate=on * apc * prebound,
                    per_cycle=[move(1, prebound, held), spend(1, apc)], publish_extent=True)
    escape = cycle(rate=off * held,
                   per_cycle=[move(1, held, prebound), form(1, apc)])
    separate = cycle(rate=release * completed,
                     per_cycle=[move(1, completed, tagged), form(1, rb), form(1, apc)])


class Skp2Addition(Component):
    source = (
        "Three Ub per Reactome complex. Borrow cyclin B donor order "
        "and 1/(U T) effective transfer, UBE2C first then two UBE2S. "
        "Assume uninterrupted scaffold occupancy."
    )
    current: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    add = cycle(rate=transfer * current * charged,
                per_cycle=[move(1, current, product), move(1, charged, idle)], publish_extent=True)


prebound = cell.stock(nucleus, "rb1_bound_skp2", U)
stages = tuple(cell.stock(nucleus, f"rb1_apc_fzr1_skp2_ub{i}", U) for i in range(4))
tagged, busy, retired = tuple(cell.stock(nucleus, name, U) for name in (
    "apc_triub_skp2", "proteasome_apc_skp2", "apc_skp2_peptide_units",
))
parts: tuple[Component, ...] = (
    RbPresentation(rb=rb1, apc=active, client=receptor, prebound=prebound, held=stages[0],
                   completed=stages[3], tagged=tagged),
    Access(pool=prebound).named("rb1_skp2_recruit_access"),
    Access(pool=stages[0]).named("rb1_skp2_escape_access"),
    *(Skp2Addition(current=stages[i], product=stages[i + 1], charged=charged_s if i else charged_c,
                   idle=ube2s if i else ube2c).named(f"apc_skp2_add_{i + 1}") for i in range(3)),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_apc_skp2"),
    TriUbDisposal(occupied=busy, free=nuclear_slots, ub=ubiquitin, peptides=retired)
    .named("digest_apc_skp2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stages, prebound, tagged, busy, retired)}

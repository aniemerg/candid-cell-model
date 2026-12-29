"""PMC4338339. Human RNA-dependent association with SF1 and
U2AF65 motivates an optional cohort occupying their joint early
state. Treat both shared RNA engagements equally as representative
substrates. No locus-specific exon preference assigned. Assume
PRPF40B can leave on its own or return with SF1 during handoff.
Keep the original handoff rate in either case.

At fixed PRPF40B compare incoming ACTB for PRPF40B available on
ALDH2. Include each held state in SF1, PRPF40B and U2AF balances.
These are commitments on pre-existing transcripts. Do not withdraw
U2 until downstream loading or add a second RNA copy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_early_commitment as early
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AssistedHandoff(Component):
    source = "Match SF1 handoff 0.5 T at 1 U free U2 with 1 U half-response."
    held: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    sf1: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    maximum = parameter(4 / T, nonnegative=True)
    advance = cycle(rate=maximum * held * particle / (particle + 1 * U),
                    per_cycle=[move(1, held, joint), form(1, sf1), form(1, factor)], publish_extent=True)


free, actb, aldh2 = (
    cell.stock(nucleus, name, U) for name in
    ("available_prpf40b", "actb_sf1_u2af_prpf40b", "aldh2_sf1_u2af_prpf40b")
)
parts: tuple[Component, ...] = (
    Access(pool=free).named("prpf40b_access"),
    *(component for label, joint, held, ready in (
        ("actb", early.actb, actb, early.af.actb_u2af),
        ("aldh2", early.aldh2, aldh2, early.af.aldh2_u2af),
    ) for component in (
        # Keep capacity above the 4/T limiting handoff rate.
        Access(pool=joint, ceiling=6 / T).named(label + "_sf1_prpf40b_access"),
        Access(pool=held, ceiling=6 / T).named(label + "_prpf40b_exit"),
        # Assume 0.5 T capture at unit factor and 2 T unassisted dwell.
        CapPartner(cap=joint, partner=free, occupied=held).named(label + "_prpf40b_binding"),
        AssistedHandoff(held=held, particle=early.af.free_u2, joint=ready, sf1=early.sf1,
                        factor=free).named(label + "_prpf40b_handoff"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, actb, aldh2)}

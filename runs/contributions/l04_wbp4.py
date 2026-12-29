"""O75554, PMIDs 28781166 and 28838205. Human B particle and
biochemical data support FBP21 association with Brr2 and decreased
U4/U6 unwinding. Model this interval after stabilization, within the
committed cohort. Allow recovery when WBP4
dissociates or residual helicase activity succeeds. No second
ATP-consuming reaction. Preserve the original SNRNP200 release step.

Compare 0 and 1 U nuclear WBP4 at matched committed input for U4
recycling and KIN17 recruitment. Count held in WBP4, U4, U5 and U6
totals. No additional spliced RNA is created.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_u46 as particles
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class BParticleRestraint(CapPartner):
    source = "Assume 2/T capture at unit WBP4 to match unwinding, and 2 T residence."


free = cell.stock(nucleus, "available_wbp4", U)
held = cell.stock(nucleus, "wbp4_committed_u4_u6_u5", U)
parts: tuple[Component, ...] = (
    Access(pool=particles.pre_b).named("committed_u4_u6_u5_access"),
    BParticleRestraint(cap=particles.pre_b, partner=free, occupied=held),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}


class ResidualUnwinding(Component):
    source = (
        "PMC5570060 Fig 4G. Brr2 helicase region with Prp8 Jab1 fragment "
        "showed 0.57 versus 0.21 per minute with FBP21 fragment. Transfer "
        "only the latter to former ratio to bound Brr2 activity, scaled "
        "to ordinary 2/T at unit ATP. Assume no FBP21 release until success."
    )
    protected: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    activity = parameter((2 * 0.21 / 0.57) / (U * T), nonnegative=True)
    unwind = cycle(rate=activity * protected * atp,
                   per_cycle=[move(1, protected, activated), form(1, released), form(1, factor),
                              form(1, enzyme), move(1, atp, adp), form(1, pi)], publish_extent=True)


# Compare WBP4 pulses for active helicase available to TSSC4. Include
# protected in both held-particle and SNRNP200 totals. The alternative
# exit returns Brr2 without ATP use and leaves WBP4 on the particle.
protected = cell.stock(nucleus, "wbp4_brr2_committed", U)
parts += (
    Access(pool=held).named("wbp4_particle_access"),
    Access(pool=protected).named("wbp4_brr2_access"),
    # Match WBP4 capture and 2 T residence. Major B module shares Brr2.
    CapPartner(cap=held, partner=particles.helicase, occupied=protected).named("wbp4_brr2_capture"),
    ResidualUnwinding(protected=protected, factor=free, enzyme=particles.helicase, atp=particles.atp_c,
                      adp=particles.adp_c, pi=particles.phosphate_c, released=particles.u4,
                      activated=particles.activated),
)
start[protected] = 0 * U

"""Compare apoB loading and BET1 availability across SEC16A inputs
at fixed free SEC23A, SEC24D and SAR1B-GTP. Each intermediate holds
one inner coat and one GTP. Docked holds one SEC16A-SEC13 set.
Departed carrier holds Q set and coat slot instead. One phosphate
returns on SAR1B release. Compare Q availability and SEC23A
recapture with and without Golgi CK1delta. Count retained carriers
in SEC23A, SEC24D, slot and Q balances, and marked SEC23A as
holding one phosphate until reset. Vary PP6 at fixed ANKRD28 to
follow SEC24D availability for the next Q set. Count each paired
intermediate with one phosphate and marked SEC24D with one.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_sar1b as sar, l11_sec24d as cargo
from runs.contributions.l08_sec16b import occupied
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ulk_sec23a import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l12_ankrd28 import active as pp6
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.protein_turnover import degradation, synthesis


class ExitSiteContact(Component):
    source = (
        "R-HSA-5694417 PMIDs 22675024, 17005010 SEC16 localization "
        "of nascent COPII. Choose one active SAR1B, SEC23A and SEC24D "
        "per inner unit, one SEC16A-SEC13 allotment as scaffold proxy, "
        "TFG permissive. PMIDs 18843296, 27413010 support the Q set "
        "as a compatible C/D client. Assume reversible recruitment "
        "at SEC16 unit encounter and 1 T dwell, using generic coat "
        "slot for remaining capacity. Release scaffold upon budding. "
        "Borrow SEC24D packaging and GAP-assisted uncoating scales, "
        "water buffered. No extra nucleotide exchange beyond SEC12."
    )
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    sec23: Stock = reads_amount(U)
    sec24: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    packaging = parameter(0.9 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1.6 / T, nonnegative=True)
    assemble = cycle(rate=association * active * sec23 * sec24,
                     per_cycle=[move(1, active, inner), spend(1, sec23), spend(1, sec24)])
    split = cycle(rate=escape * inner,
                  per_cycle=[move(1, inner, active), form(1, sec23), form(1, sec24)])
    dock = cycle(rate=binding * inner * scaffold,
                 per_cycle=[move(1, inner, docked), spend(1, scaffold)], publish_extent=True)
    leave = cycle(rate=escape * docked, per_cycle=[move(1, docked, inner), form(1, scaffold)])
    bud = cycle(rate=packaging * docked * cargo * coat,
                per_cycle=[move(1, docked, carrier), spend(1, cargo), spend(1, coat), form(1, scaffold)])
    release = cycle(rate=hydrolysis * carrier,
                    per_cycle=[move(1, carrier, retained), form(1, resting), form(1, pi)],
                    publish_extent=True)


class GolgiUncoat(Component):
    source = (
        "R-HSA-5694441 PMID 21532587. Borrow yeast Hrr25 directionality "
        "for mammalian Golgi CK1delta. Assume permissive TRAPP tethering "
        "after SAR1B loss. One effective phosphate blocks SAR1 rebinding "
        "until buffered phosphatase reset. Distinct from ULK1 mark. "
        "Assume 1/T tagging at unit ATP and kinase, 1 T reset, 1 T basal "
        "coat loss and tagging coupled to release as a "
        "hypothesis for improved fusion competence. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    # R-HSA-5694421 PMIDs 21532587 and 23864707. Extend yeast
    # Sec24/Sit4 to SEC24D with the accessible ANKRD28 PP6 trimer
    # as hypothesis. Mammalian PP6 coat redistribution alone does
    # not establish the isoform or regulatory subunit. Assume an
    # additional CK1delta transfer on a subset prior to release.
    # Borrow PP6 MOB1 activity. Ignore turnover of this short pulse.
    paired: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    sec23: Stock = reads_amount(U)
    sec24: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    basal = parameter(1 / T, nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    shed = cycle(rate=basal * retained, per_cycle=[
        move(1, retained, released), form(1, coat), form(1, sec23), form(1, sec24)])
    second = parameter(1 / (U * U * T), nonnegative=True)
    reuse = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * enzyme * retained * atp,
                per_cycle=[move(1, retained, paired), move(1, atp, adp)])
    uncoat = cycle(rate=basal * paired, per_cycle=[
        move(1, paired, released), form(1, coat), form(1, marked), form(1, sec24)], publish_extent=True)
    double = cycle(rate=second * enzyme * paired * atp, per_cycle=[
        move(1, paired, released), form(1, coat), form(1, marked), form(1, blocked),
        move(1, atp, adp)], publish_extent=True)
    recycle = cycle(rate=reuse * phosphatase * blocked,
                    per_cycle=[move(1, blocked, sec24), form(1, pi)], publish_extent=True)
    restore = cycle(rate=reset * marked, per_cycle=[move(1, marked, sec23), form(1, pi)])


inner, docked, carrier = states = tuple(cell.stock(cytosol, name, U) for name in (
    "sar1b_gtp_sec23a_sec24d", "sec16a_sec13_sar1b_gtp_sec23a_sec24d", "sar1b_sec23a_sec24d_copii_qset",
))
retained = cell.stock(cytosol, "golgi_sec23a_sec24d_copii_qset", U)
marked = cell.stock(cytosol, "ck1d_p_sec23a", U)
kinase = cell.stock(cytosol, "golgi_accessible_csnk1d", U)
paired = cell.stock(cytosol, "golgi_p_sec23a_sec24d_copii_qset", U)
blocked = cell.stock(cytosol, "ck1d_p_sec24d", U)
parts: tuple[Component, ...] = (
    ExitSiteContact(active=sar.active, resting=sar.resting, sec23=free, sec24=cargo.adaptor,
                    scaffold=occupied, inner=inner, docked=docked, cargo=cargo.er, coat=cargo.free,
                    carrier=carrier, retained=retained, pi=sar.phosphate_c),
    Access(pool=paired).named("golgi_tagged_sec23_release_access"),
    GolgiUncoat(paired=paired, blocked=blocked, phosphatase=pp6, enzyme=kinase, retained=retained, marked=marked,
                coat=cargo.free, sec23=free, sec24=cargo.adaptor, released=cargo.q,
                atp=atp_c, adp=adp_c, pi=sar.phosphate_c),
    Access(pool=retained).named("golgi_sec23a_release_access"),
    synthesis(kinase, 0.1 * U / T, source="Assume balanced Golgi unit cohort separate from nuclear CK1delta."),
    degradation(kinase, 0.1 / T, source="Borrow nuclear CK1delta mean 10 T lifetime."),
    *(Access(pool=s).named("sec16_contact_" + label) for s, label in (
        (occupied, "scaffold"), (cargo.adaptor, "sec24d"), (inner, "inner"), (docked, "docked"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start.update({blocked: 0 * U, paired: 0 * U, retained: 0 * U, marked: 0 * U, kinase: 1 * U})

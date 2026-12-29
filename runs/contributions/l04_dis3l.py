"""Split the existing inactive ACTB and ALDH2 clearance routes.

R-HSA-430028 and human exosome purification in PMC2910272 support
a cytoplasmic DIS3L-containing complex distinct from nuclear RRP6.
PMID 35120588 resolves human SKI channeling of ribosome-bound RNA.
Assume half of incoming inactive messages still have a terminal 80S
contact during presentation, with rapid exchange between states.
Use one ATP as a minimum opening step (Q15477, RHEA:13065), not a
full translocation cost. Ignore water and protons. Both routes retain
DIS3L and SKIC2. The unassisted route covers exposed RNA ends.
Assume one residual short cap per digested message and count body
equivalents without assigning base composition. No normal intact
transcript is accessible until the existing shortening step.

Replace the old inferred 25% short-cap yield with competing digestion.
At unit active enzyme and low RNA, match that fraction of each basal
clearance hazard. Higher RNA saturates the shared route. Compare
0.1 vs 1 U exosome at matched inactive inputs. Sum residual caps and
cytosolic DcpS hydrolysis extent against digested body equivalents.
Add all four intact-message digestion extents to ordinary clearance.

doi:10.1038/nsmb.1530, Fig 1, human surveillance fragments. Assign
the capped upstream piece to cytoplasmic DIS3L after ribosome release.
Assume an exposed end with equal access, no remaining tail or SKI
opening. Count one DcpS substrate per cleared upstream piece and track
it independently of the downstream XRN1 product. Compare matched
inactive RNA with increasing incision for diversion of ALDH2 to LSM.
Include cleared upstream pieces in the residual cap balance.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions import l05_dtd1 as products, l04_dcps as cyt, translation as tr
from runs.contributions import l10_exchange as energy, l10_nak as ions
from runs.contributions.l04_smg6 import upstream
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytoplasmicExosome(Component):
    source = (
        "R-HSA-430028. Assume equal access and 1 U half-saturation "
        "like DcpS. Use 2/T mobilization limits above reference decay."
    )
    ski: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    pieces: Stock = reads_amount(U)
    caps: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    bodies: Stock = reads_amount(U)
    first: Flow = reads_flow(U / T)
    second: Flow = reads_flow(U / T)
    fraction = parameter(0.25, within=(0, 1))
    ceiling = parameter(2 / T, nonnegative=True)
    access_a = share(actb, capacity=ceiling * actb, grant=proportional)
    access_b = share(aldh2, capacity=ceiling * aldh2, grant=proportional)
    ordinary_a = control(target=first, replace=first.baseline * (1 - fraction))
    # l04_dcp2 now carries the remaining ALDH2 exit through LSM1-7.
    ordinary_b = control(target=second, replace=0 * second.baseline)
    _common = enzyme / (1 * U + actb + aldh2 + fragment)
    _availability = fraction * _common
    # The upstream fragment is fully assigned to the exosome. Borrow
    # the 0.5/T low-input clearance scale at unit enzyme.
    clear_fragment = cycle(
        rate=tr.actb_decay.clearance * fragment * _common,
        per_cycle=[spend(1, fragment), form(1, pieces), form(1, caps)], publish_extent=True,
    )
    assisted = parameter(0.5, within=(0, 1))
    # Assume independent saturation at 1 U SKI and ATP. Normalize to
    # the original presentation rate with both partners at 1 U.
    _gated = assisted * _availability * 4 * ski / (ski + 1 * U) * atp / (atp + 1 * U)
    digest_a = cycle(
        rate=tr.actb_decay.clearance * actb * _availability * (1 - assisted),
        per_cycle=[spend(1, actb), form(1, caps), form(1, bodies)], publish_extent=True,
    )
    digest_b = cycle(
        rate=tr.aldh2_decay.clearance * aldh2 * _availability * (1 - assisted),
        per_cycle=[spend(1, aldh2), form(1, caps), form(1, bodies), form(12, amp)], publish_extent=True,
    )


    ski_a = cycle(
        rate=tr.actb_decay.clearance * actb * _gated,
        per_cycle=[spend(1, actb), form(1, caps), form(1, bodies),
                   spend(1, atp), form(1, adp), form(1, phosphate)], publish_extent=True,
    )
    ski_b = cycle(
        rate=tr.aldh2_decay.clearance * aldh2 * _gated,
        per_cycle=[spend(1, aldh2), form(1, caps), form(1, bodies), form(12, amp),
                   spend(1, atp), form(1, adp), form(1, phosphate)], publish_extent=True,
    )


ski = cell.stock(cytosol, "active_skic2_ski_complex", U)
active = cell.stock(cytosol, "active_dis3l_exosome", U)
bodies = cell.stock(cytosol, "dis3l_digested_bodies", U)
pieces = cell.stock(cytosol, "dis3l_smg6_upstream_cleared", U)
route = CytoplasmicExosome(fragment=upstream, pieces=pieces,
                           ski=ski, atp=energy.atp_c, adp=energy.adp_c, phosphate=ions.phosphate_c,
                           enzyme=active, actb=tr.actb_inactive, aldh2=tr.aldh2_inactive,
                           amp=products.amp, caps=cyt.caps, bodies=bodies, first=tr.actb_decay.clear,
                           second=tr.aldh2_decay.clear)
parts: tuple[Component, ...] = (
    route,
    synthesis(ski, 0.1 * U / T, source="Effective assembled SKI supply at unit reference."),
    degradation(ski, 0.1 / T, source="Borrow DIS3L lifetime of 10 T."),
    synthesis(active, 0.1 * U / T, source="Effective cytosolic exosome assembly for 1 U reference."),
    degradation(active, 0.1 / T, source="Borrow nuclear exosome 10 T turnover."),
)
start: dict[Stock, Quantity] = {pieces: 0 * U, ski: 1 * U, active: 1 * U, bodies: 0 * U}


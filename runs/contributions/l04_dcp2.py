"""Follow the decapping branch of the supplied surveillance cohort.

Q8IU60 GO:0140933 EXP 523747–48. Human DCP2 biochemical and cellular
work (PMC139098) motivates release of methyl-GDP and a monophosphate
RNA body. Hydrolysis uses buffered water, no extra nucleotide. Model
only capped, decay-committed messages routed to this branch. Skip any
additional deadenylation delay. Neither bulk RNA clearance nor DcpS
scavenger substrates are duplicated.

Use one XRN1 pool for exposed monophosphate bodies from decapping and
the ENDOV downstream fragment. Eligibility of the latter assumes no
blocking structure. Pool processive degradation to body equivalents,
not nucleotide counts. Use the shared bulk clearance scale (0.5/T at
unit enzyme), allowing twice that rate for the initial cap hydrolysis.
All enzyme rates and supplies synthetic.
"""
from cellmodel import Flow, reads_flow, control, share, proportional, Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l04_endov as endov, l04_smg1 as nmd
from runs.contributions import l04_dcps as scavenger, translation as tr, l05_dtd1 as products
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Decapping(Component):
    source = "Q8IU60. Assume active DCP2 includes required cofactors."
    enzyme: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * capped,
        per_cycle=[spend(1, capped), form(1, body), form(1, cap)],
        publish_extent=True,
    )


class Exonuclease(Component):
    source = "XRN1 Q8IZH2. Assume equal affinity and competition for accessible 5-prime ends."
    enzyme: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    cut_body: Stock = reads_amount(U)
    aldh: Stock = reads_amount(U)
    lsm: Stock = reads_amount(U)
    done: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    are: Stock = reads_amount(U)
    are_done: Stock = reads_amount(U)
    cut_cleared: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    activity = parameter(0.5 / T, nonnegative=True)
    _common = activity * enzyme / (body + fragment + cut_body + are + aldh + 1 * U)
    clear_aldh = cycle(
        rate=_common * aldh,
        per_cycle=[spend(1, aldh), form(1, lsm), form(1, done), form(12, amp)],
        publish_extent=True,
    )
    digest = flow(source=body, target=cleared, rate=_common * body, publish_total=True)
    trim = flow(source=fragment, target=fragments, rate=_common * fragment, publish_total=True)
    clear_cut = flow(source=cut_body, target=cut_cleared, rate=_common * cut_body, publish_total=True)
    clear_are = flow(source=are, target=are_done, rate=_common * are, publish_total=True)


dcp2 = cell.stock(cytosol, "active_dcp2", U)
xrn1 = cell.stock(cytosol, "active_xrn1", U)
body = cell.stock(cytosol, "nmd_decapped_body", U)
cap = cell.stock(cytosol, "m7gdp", U)
cleared = cell.stock(cytosol, "nmd_cleared_bodies", U)
fragments = cell.stock(cytosol, "endov_cleared_downstream", U)
smg6_body = cell.stock(cytosol, "smg6_downstream", U)
smg6_cleared = cell.stock(cytosol, "smg6_cleared_downstream", U)
are_body = cell.stock(cytosol, "are_decapped", U)
are_cleared = cell.stock(cytosol, "are_cleared", U)
decapping = Decapping(enzyme=dcp2, capped=nmd.committed, body=body, cap=cap)
lsm = cell.stock(cytosol, "available_lsm1_7", U)
aldh = cell.stock(cytosol, "lsm1_7_decapped_aldh2", U)
done = cell.stock(cytosol, "digested_aldh2_bodies", U)
clearance = Exonuclease(aldh=aldh, lsm=lsm, done=done, amp=products.amp,
                        are=are_body, are_done=are_cleared,
                        cut_body=smg6_body, cut_cleared=smg6_cleared,
                        enzyme=xrn1, body=body, fragment=endov.right, cleared=cleared, fragments=fragments)
parts: tuple[Component, ...] = (
    decapping, clearance,
    *(part for enzyme in (dcp2, xrn1) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume effective cytosolic enzyme supply."),
        degradation(enzyme, 0.1 / T, source="Assume slow replacement as for ENDOV."),
    )),
)
start: dict[Stock, Quantity] = {
    are_body: 0 * U, are_cleared: 0 * U,
    smg6_body: 0 * U, smg6_cleared: 0 * U,
    dcp2: 1 * U, xrn1: 1 * U, body: 0 * U, cap: 0 * U, cleared: 0 * U, fragments: 0 * U,
}


class ALDH2Fate(Component):
    source = (
        "R-HSA-429845. Hold one LSM1-7 per decapped body until XRN1 "
        "returns it. Track body hydrolysates in RNA equivalents and the "
        "12 A tail from l04_pan2 in AMP units for both directions. "
        "At 1 U partners borrow the 0.5/T bulk rate and DcpS split. "
        "Assume rapid LSM loading with DCP2 and 3/T access like ARE export."
    )
    direct: Flow = reads_flow(U / T)
    inactive: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    decapped: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    replace_bulk = control(target=direct, replace=0 * direct.baseline)
    access = share(inactive, capacity=ceiling * inactive, grant=proportional)
    decap = cycle(
        rate=(1 - scavenger.scavenge.fraction) * capture * inactive * enzyme * ring,
        per_cycle=[spend(1, inactive), spend(1, ring), form(1, decapped), form(1, released)],
    )
    reverse_digest = cycle(
        rate=scavenger.scavenge.fraction * tr.aldh2_decay.clearance * inactive,
        per_cycle=[spend(1, inactive), form(1, residual), form(1, digested), form(12, amp)],
    )


parts += (ALDH2Fate(direct=tr.aldh2_decay.clear, inactive=tr.aldh2_inactive, ring=lsm,
                    enzyme=dcp2, decapped=aldh, released=cap, residual=scavenger.caps,
                    digested=done, amp=products.amp),)
start.update({lsm: 1 * U, aldh: 0 * U, done: 0 * U})

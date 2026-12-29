"""Internalized L1CAM returns to the surface, to the leading edge on microtubules.

l01_l1cam stopped at internal L1CAM, which nothing used. At a matched
neuronal L1CAM pulse vary microtubule polymer. Compare leading-edge
surface L1CAM for ezrin, radixin and shootin coupling, central surface
L1CAM for AP2 recapture, and the internal pool. Each return moves one
receptor and nothing else. AP2, clathrin and dynamin were already
returned at scission in l01_l1cam. Count internal L1CAM once in the
receptor total. Implemented without execution. No behavior here has
been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_l1_flow import central
from runs.contributions.l01_l1cam import internal, surface
from runs.contributions.l06_ift74 import polymer


class L1Return(Component):
    source = (
        "R-HSA-392749. PMID 10804209 (measured, axonal growth cones): "
        "L1 taken up in the central domain sits in vesicles along "
        "microtubules, moves centrifugally into the peripheral domain "
        "in a way that needs dynamic microtubules there, and is "
        "reinserted at the leading edge, from where it moves back on "
        "the surface. Growth cones advancing without L1 recycle it "
        "within the central domain. PMID 16330023 (HEK293): clustered "
        "L1 with beta1 integrin enters Rab5-positive early endosomes "
        "by the AP2 motif. PMID 9651214 AP2-dependent uptake. Lump "
        "uncoating, early endosome passage and carrier formation "
        "into the internal stock. Assume the leading-edge route "
        "saturates with microtubule polymer at a 1 U midpoint and "
        "matches the 0.5/T retrograde surface transit of l01_l1_flow, "
        "so the loop is balanced at ample polymer. Assume 0.1/T local "
        "reinsertion into the central surface. No motor is named in "
        "the source, so none is charged and no ATP is assigned, an "
        "unknown and not a zero. Polymer is read and not consumed. "
        "Beta1 integrin co-transport and Rab5 are not resolved. "
        "Hepatocyte AP2 and CLTA copies and half-lives in the queue "
        "record are whole-cell and set no U or T here."
    )
    internal: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    edge: Stock = reads_amount(U)
    central: Stock = reads_amount(U)
    travel = parameter(0.5 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    local = parameter(0.1 / T, nonnegative=True)
    reinsert = flow(source=internal, target=edge,
                    rate=travel * internal * track / (midpoint + track), publish_total=True)
    resurface = flow(source=internal, target=central, rate=local * internal, publish_total=True)


parts: tuple[Component, ...] = (
    L1Return(internal=internal, track=polymer, edge=surface,
             central=central).named("l11_l1_recycle_return"),
)
# No new stock. Internal L1CAM keeps its declaration and zero start in l01_l1cam.
start: dict[Stock, Quantity] = {}

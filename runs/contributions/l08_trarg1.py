"""Optional adipocyte-like GLUT4 pulse under maintained stimulation.

Q8IXB3 rows 529735, 529748 (ISS) and P14672 GO:0055056. PMID 26629404
Fig 4, adipocytes: TUSC5/TRARG1 supports sustained GLUT4 recycling. Keep
initial delivery independent of TRARG1 and regulate repackaging after
internalization. Collapse sorting and release steps (PMID 24778187) into
one delay. The shared EXOC6B and SNARE sets stand in for local machinery.
Treat one carrier U as one GLUT4 vesicle-load equivalent. No new synthesis
or loss of this labeled cohort during redistribution.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l11_exocyst as ex
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Glut4Reuse(Component):
    source = (
        "Assume 1 T endocytosis time. At 1 U regulator, repackaging has "
        "the same timescale, with one fifth retained as basal return. "
        "Share surface SNAREs on the 2/T pairing scale of l11_exocyst."
    )
    regulator: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    uptake = parameter(1 / T, nonnegative=True)
    basal = parameter(0.2 / T, nonnegative=True)
    recycling = parameter(0.8 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ready, capacity=ceiling * ready, grant=proportional)
    retrieve = flow(source=surface, target=internal, rate=uptake * surface, publish_total=True)
    return_load = flow(
        source=internal, target=mobile, rate=(basal + recycling * regulator) * internal,
        publish_total=True,
    )


class Glut4Transport(Component):
    source = (
        "P14672 facilitated D-glucose transport. Assume equal reference "
        "volumes and symmetric unsaturated transport with a one T initial "
        "exchange time per unit surface pool. No glucose phosphorylation "
        "included here. Gross inward minus outward transfer gives net gain."
    )
    transporter: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    _activity = permeability * transporter
    inward = flow(source=outside, target=inside, rate=_activity * outside, publish_total=True)
    outward = flow(source=inside, target=outside, rate=_activity * inside, publish_total=True)


trarg1 = cell.stock(cytosol, "vesicle_trarg1", U)
mobile = cell.stock(cytosol, "glut4_storage_vesicles", U)
held = cell.stock(cytosol, "glut4_exocyst_bound", U)
surface = cell.stock(cytosol, "surface_glut4", U)
internal = cell.stock(cytosol, "endosomal_glut4", U)
outside = cell.stock(cytosol, "glucose_outside", U)
glucose = cell.stock(cytosol, "glucose", U)
supply = synthesis(trarg1, 0 * U / T, source="No further TRARG1 delivery during this pulse.")
loss = degradation(trarg1, 0.1 / T, source="Assume 10 T lifetime, slow relative to recycling.")
delivery = ex.Exocyst(mobile=mobile, free=ex.free, bound=held, membrane=surface,
                      ready=ex.ready, cis=ex.cis).named("glut4_delivery")
reuse = Glut4Reuse(regulator=trarg1, surface=surface, internal=internal, mobile=mobile, ready=ex.ready)
transport = Glut4Transport(transporter=surface, outside=outside, inside=glucose)
parts: tuple[Component, ...] = (
    supply, loss, delivery, reuse, transport,
    # Both hexose pools declared here are drawn by several carriers --
    # GLUT4 transport, the GLUT1 routes of l08_glut1 and the GLUT2 exit
    # of l08_glut2 -- and by the kinases, with no published split.
    Access(pool=glucose).named("cytosolic_glucose_access"),
    Access(pool=outside).named("outside_glucose_access"),
)
# Add e.g. 0.5 U mobile with 1 U each outside glucose and TRARG1. Count
# mobile + held + surface + internal once, and held in total exocyst.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (mobile, held, surface, internal, trarg1, outside, glucose)
}

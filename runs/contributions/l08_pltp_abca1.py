"""R-HSA-266299. PLTP on ABCA1 passes cell cholesterol and phospholipid to HDL.

PMID 14559902 (Oram 2003, murine macrophages and ABCA1-transfected
BHK cells): when ABCA1 is induced, PLTP promotes cholesterol and
phospholipid efflux, most strongly with HDL present. PLTP and
apoA-I bind common ABCA1 sites, each blocks cross-linking of the
other, and both stabilize ABCA1. PLTP acts as an intermediary that
hands cellular lipid to lipoprotein particles. Reactome writes the
step as spherical HDL gaining cholesterol and phospholipid in equal
numbers.

Secreted PLTP of l11_pltp binds surface ABCA1 of l09_abca1 one to
one. While bound it moves one outer-leaflet phosphatidylcholine
and one surface cholesterol onto offered HDL per event. The
cholesterol joins the HDL free cholesterol tracer that LCAT
esterifies and SR-BI returns. The phosphatidylcholine is counted
in a new HDL tracer.

Free ABCA1 is the partner that becomes limiting. ApoA-I lipidation
in l04_apoa1_ppara reads free ABCA1, so PLTP on the transporter
lowers nascent HDL formation, the measured mutual blocking. PLTP
held on ABCA1 is not available for vesicle PE transfer in
l11_pltp. Only free ABCA1 is lost in l09_abca1, so occupied
transporter is protected, the measured stabilization. Occupied
ABCA1 keeps moving phosphatidylcholine outward at the l09_abca1
rate and ATP cost.

Outer-leaflet phosphatidylcholine and surface cholesterol are also
drawn by ABCG1, ABCG4, SR-BI exchange and apoA-I lipidation. HDL
is the acceptor and is not used up. The small efflux by PLTP
without HDL is left out.

Compare HDL cholesterol tracer, nascent HDL formation and surface
ABCA1 at equal HDL across PLTP supply. Count ABCA1 and PLTP in
free and bound. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_osbpl2 import surface as surface_cholesterol
from runs.contributions.l06_abcg4 import cargo as hdl_free_cholesterol
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l09_abca1 import OutwardPC, active as abca1, inner, outer
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_pltp import free as pltp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntermediaryEfflux(Component):
    source = (
        "PMID 14559902 for binding to ABCA1, HDL dependence and "
        "cholesterol with phospholipid as cargo. No rate or affinity "
        "is transferred. Assume 1/(U T) binding and 0.5/T release, "
        "the unit encounter and 2 T dwell used for other surface "
        "contacts here. Assume 1/(U U T) transfer at saturating HDL "
        "with a 1 U HDL midpoint, and one phosphatidylcholine with "
        "one cholesterol per event after the Reactome 1:1 count. "
        "PLTP and ABCA1 are retained. The ATP cost stays with "
        "outward phosphatidylcholine movement."
    )
    carrier: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    particle_pc: Stock = reads_amount(U)
    particle_sterol: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=association * carrier * transporter,
                 per_cycle=[spend(1, carrier), spend(1, transporter), form(1, held)])
    unbind = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, carrier), form(1, transporter)])
    transfer = cycle(rate=activity * held * pc * sterol * acceptor / (half + acceptor),
                     per_cycle=[move(1, pc, particle_pc), move(1, sterol, particle_sterol)],
                     publish_extent=True)


class OccupiedOutwardPC(OutwardPC):
    source = (
        "Assume PLTP-occupied ABCA1 keeps the l09_abca1 outward "
        "phosphatidylcholine activity, one ATP per lipid. PMID "
        "14559902 reports efflux through the occupied transporter "
        "and does not measure its ATPase."
    )


held = cell.stock(cytosol, "surface_abca1_pltp", U)
hdl_pc = cell.stock(cytosol, "hdl_pc_tracer", U)
parts: tuple[Component, ...] = (
    IntermediaryEfflux(carrier=pltp, transporter=abca1, held=held, pc=outer,
                       sterol=surface_cholesterol, acceptor=hdl, particle_pc=hdl_pc,
                       particle_sterol=hdl_free_cholesterol).named("l08_pltp_abca1_efflux"),
    OccupiedOutwardPC(active=held, inner=inner, outer=outer, atp=atp_c, adp=adp_c,
                      pi=phosphate_c).named("l08_abca1_pltp_outward_pc"),
)
start: dict[Stock, Quantity] = {held: 0 * U, hdl_pc: 0 * U}

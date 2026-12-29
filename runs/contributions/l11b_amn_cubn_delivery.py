"""AMN carries CUBN from the Golgi to the apical membrane, which is where cubam comes from.

GP-Q9BXJ7-0043001 is the human GO annotation AMN Q9BXJ7, GO:0043001
Golgi to plasma membrane protein transport, IDA from PMID 14576052, with
has_input UniProtKB:O60494 (CUBN); the same study annotates AMN to
GO:0038024 cargo receptor activity. Fyfe, Madsen, Hojrup, Christensen,
Tanner, Verroust, He and Moestrup, Blood 2004, 103(5):1573-9, measured
in transfected cells and tissue that cubilin needs amnionless to leave
the biosynthetic pathway and reach the apical plasma membrane, and that
the two form the functional cubam receptor. AMN provides the membrane
anchor and the trafficking determinant; CUBN is the cargo.

The distinct step that was missing. l06_cubam models the apical cubam
receptor as a closed cohort, `apical_cubam`, starting at 0.25 U with no
biogenesis: the receptor was already at the surface and nothing made it.
That is exactly the annotated step. This file adds it, and it is the one
place in the cell where apical cubam is formed, so the receptor cohort
the uptake routes share now has a source.

Source, destination and coupled exchange. The source is a Golgi cohort
of CUBN and AMN declared and owned here; the destination is l06_cubam's
apical surface pool; the coupled exchange is the stoichiometric one that
l06_cubam already cites from CPX-5774, three CUBN per AMN, so each
delivery event spends three CUBN and one AMN and forms one apical cubam
complex. Nothing is created: the complex is the countable form those
subunits take at the destination, and l06_cubam's own recycling keeps it
there.

What uses it at the destination. Every complex delivered joins the pool
that l06_cubam's CubamEntry docks with external IF-B12 and that
l08_cubam_apoa1 docks with filtered apoA-I, both through the single
allocation l06_cubam publishes, and that the DAB2 pit budget of
l11_dab2 and l12_prl competes for on entry. More delivery therefore
raises IF-B12 and apoA-I internalization without touching either ligand
route, and the two ligands keep competing for the larger cohort.

Values. Measured: AMN at 4.62e+04 copies/cell in primary human
hepatocytes (Niu et al. 2022, PMID 35579278, EV2 Tab3 row 8738,
estimated median of 3; whole-cell, so compartment, ploidy and the
biosynthetic fraction are unknown and the number is not mapped onto U).
Assumed: a finite Golgi pulse of 0.25 U AMN and 0.75 U CUBN, in the 1:3
ratio the complex needs and on the scale of l06_cubam's own 0.25 U
surface cohort, illustrative rather than an abundance estimate.
Borrowed: l06_cubam's 1/(U T) binding scale for the delivery
coefficient, since PMID 14576052 reports the requirement and direction
but no rate. No reverse step and no turnover for the Golgi cohorts: this
is a one-way biosynthetic pulse, and the delivered complex takes on
l06_cubam's recycling and whatever loss that file gives it, which leaves
pre-surface degradation of unassembled subunits unmodeled and is the
clearest thing to replace here.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_cubam import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalCubamDelivery(Component):
    source = (
        "Q9BXJ7 GO:0043001 IDA with has_input CUBN O60494 and GO:0038024 "
        "cargo receptor activity, both from PMID 14576052 (Fyfe et al., "
        "Blood 2004): cubilin reaches the apical plasma membrane only with "
        "amnionless, and the two form the functional cubam receptor. "
        "Measured: the requirement, the direction and the cargo relation. "
        "Reused: the three CUBN per AMN stoichiometry l06_cubam already "
        "cites from CPX-5774, with calcium occupancy left implicit as "
        "there. Borrowed: l06_cubam's 1/(U T) scale for the delivery "
        "coefficient; no transport rate is reported. Assumed: that export, "
        "transit and apical insertion are fast enough to lump into this "
        "one step, so the Golgi cohort is the only pre-surface state, and "
        "that AMN is limiting in the sense that no complex forms without "
        "it, which is the paper's finding. One-way: no retrieval step is "
        "offered, and the delivered complex is accounted for in "
        "l06_cubam's surface, docked, loaded and internal pools."
    )
    anchor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    delivery = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=delivery * anchor * cargo,
                    per_cycle=[spend(1, anchor), spend(3, cargo), form(1, delivered)],
                    publish_extent=True)


anchor = cell.stock(cytosol, "golgi_amn", U)
cargo = cell.stock(cytosol, "golgi_cubn", U)
parts: tuple[Component, ...] = (
    ApicalCubamDelivery(anchor=anchor, cargo=cargo, delivered=surface).named(
        "l11b_amn_cubn_apical_delivery"),
)
start: dict[Stock, Quantity] = {anchor: 0.25 * U, cargo: 0.75 * U}

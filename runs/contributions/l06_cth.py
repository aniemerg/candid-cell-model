"""Follow one cytosolic sulfur cohort through two ATP-dependent ligations.

Compare initial active CTH at equal cystathionine and glutamate pulses, with glycine supplied by SHMT1.
Sum cystathionine, cysteine, gamma-glutamylcysteine and reduced GSH.
The vesicle transporter competes for glutamate. No transfer into the
distinct ER redox cohort is assumed.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cleavage(Component):
    source = (
        "P32929 GO:0004123, RHEA:14005. PMID 18476726 supports the link "
        "to GSH. Count competent PLP-loaded CTH sites, with buffered water "
        "and no competing substrates. Assume half-maximal rate at 0.5 U."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    cysteine: Stock = reads_amount(U)
    ketoacid: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(
        rate=turnover * enzyme * substrate / (substrate + 0.5 * U),
        per_cycle=[move(1, substrate, cysteine), form(1, ketoacid), form(1, ammonium)],
        publish_extent=True,
    )


class Ligation(Component):
    source = (
        "PMC2837077, GCL (EC 6.3.2.2) followed by GSS (EC 6.3.2.3). "
        "Approximate unsaturated steps at equal site activity with less "
        "GCL capacity. Omit product inhibition for small early pulses."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * U * T), nonnegative=True)
    ligate = cycle(
        rate=activity * enzyme * substrate * partner * atp,
        per_cycle=[move(1, substrate, product), spend(1, partner),
                   move(1, atp, adp), form(1, phosphate)], publish_extent=True,
    )


class GlutamateAccess(Component):
    source = "Allocate glutamate proportionally to vesicle loading and GCL."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(pool, capacity=ceiling * pool, grant=proportional)


cth = cell.stock(cytosol, "active_cth", U)
gcl = cell.stock(cytosol, "active_gcl", U)
gss = cell.stock(cytosol, "active_gss", U)
cystathionine = cell.stock(cytosol, "cystathionine", U)
cysteine = cell.stock(cytosol, "cysteine", U)
ketoacid = cell.stock(cytosol, "oxobutanoate", U)
ammonium = cell.stock(cytosol, "cth_ammonium", U)
intermediate = cell.stock(cytosol, "gamma_glutamylcysteine", U)
gsh = cell.stock(cytosol, "gsh", U)
supply = Cleavage(enzyme=cth, substrate=cystathionine, cysteine=cysteine,
                  ketoacid=ketoacid, ammonium=ammonium)
first = Ligation(enzyme=gcl, substrate=cysteine, partner=glutamate, product=intermediate,
                 atp=atp_c, adp=adp_c, phosphate=phosphate_c).named("gcl_ligation")
second = Ligation(enzyme=gss, substrate=intermediate, partner=glycine, product=gsh,
                  atp=atp_c, adp=adp_c, phosphate=phosphate_c).named("gss_ligation")
# Illustrative amounts give sequential turnover on the shared T scale.
parts: tuple[Component, ...] = (
    # Lanthionine and H2S formation in l09_cth_h2s draws on the same cysteine
    # as the GCL ligation here, so the pool needs one shared policy.
    Access(pool=cysteine).named("cytosolic_cysteine_access"),
    supply, first, second, GlutamateAccess(pool=glutamate),
    # One policy for cytosolic GSH, spent by the conjugating and
    # peroxidase routes of this cell and by selenite reduction
    # (l06_selenite_gsh). The same proportional allocation is used.
    GlutamateAccess(pool=gsh).named("cytosolic_gsh_access"),
    *(part for enzyme, amount in ((cth, 0.5), (gcl, 0.25), (gss, 0.5)) for part in (
        synthesis(enzyme, amount * 0.1 * U / T, source="Assume steady supply of active sites."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T mean active lifetime."),
    )),
)
start: dict[Stock, Quantity] = {
    cth: 0.5 * U, gcl: 0.25 * U, gss: 0.5 * U,
    cystathionine: 0 * U, cysteine: 0 * U, ketoacid: 0 * U, ammonium: 0 * U,
    intermediate: 0 * U, gsh: 0 * U,
}

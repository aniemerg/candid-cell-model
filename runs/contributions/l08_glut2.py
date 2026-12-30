"""P11168 RHEA:34915. Human GLUT2 expressed in Xenopus oocytes,
PMID 8457197. Use galactose Km 85.5 mM with GALM's assumed 1 mM/U.
Exclude the dehydroascorbate assay and hepatocyte whole-protein
half-lives, which lack a mapping to intestinal surface residence.

Apical LCT and SGLT1 supply cytosolic sugar that can feed GALK1
or leave for the interstitium. Borrow GALM's 1:2 alpha:beta split
for rapidly equilibrated external sugar. Count intracellular anomers
separately to preserve GALM exchange.

All three hexoses, through one site (R-HSA-189242, Reactome human
release 99, "SLC2A2 tetramer transports Fru, Gal, Glc from cytosol to
extracellular region"). Only galactose was carried here. The same
reference this module was built on, PMID 8457197, measures the point
that makes the extension more than a third copy: in oocytes expressing
GLUT2, D-glucose, D-fructose and maltose are each competitive
inhibitors of deoxyglucose transport, and D-glucose and maltose
competitively inhibit fructose transport, which the authors read as
the alternative substrates being carried by the same outward-facing
sugar-binding site that glucose uses. So the three hexoses are added
into the one occupancy denominator already written here rather than
given separate routes: loading any of them slows the others, in both
directions.

Which source and destination move oppositely, and what uses the cargo.
Each export takes one hexose from a cytosolic pool and puts it in the
bath, and the symmetric return does the reverse, so the two faces move
oppositely and the net direction is set only by the standing amounts.
Downstream of the cargo: the glucose pool is the one l08_trarg1 and
l08_glut1 declare and share, so sugar leaving here lands in the same
bath GLUT1 takes back up and GLUT4 delivery competes over -- the exit
and the entry now meet; the cytosolic glucose it comes from is what
ADPGK and the hexokinases draw on; the fructose pool is KHK's substrate
in l10_khk, on the way to F1P and the aldolase B split; and galactose
stays as before, feeding GALK1 or leaving. The carrier itself is the
recycled partner: it is read and retained, and one U counts a tetramer
equivalent, not a chain.

Measured and assumed for the addition. Measured: that GLUT2 carries
fructose and galactose as well as glucose, and that all of them
compete for one outward-facing site (PMID 8457197). That paper
presents Km and Ki values for each substrate, which the abstract does
not carry and which are not reproduced here, so glucose and fructose
are given the same 85.5 U scale as the galactose Km this module
already uses -- an equal weighting, assumed, and the first thing to
replace from that table. GLUT2 is the low-affinity glucose transporter
of the family, so an equal weighting understates glucose relative to
galactose rather than overstating it. Also assumed: one bath pool for
the basolateral interstitium and the bulk extracellular space, which
is how this cell treats surfaces generally, and the 1:2 anomer split
on the galactose return only, since the other two have no anomer
pools here. The hepatocyte half-lives of 168.332 and 156.356 h
(PMID 29449567, Data 2, row 7412) stay excluded for the reason this
module already gives: no mapping to intestinal surface residence.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l08_trarg1 import glucose, outside as glucose_out
from runs.contributions.l10_khk import fructose
from runs.contributions.l10_galm import beta
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntestinalGalactose(Component):
    source = (
        "Assume equal affinity of both anomers and equal effective "
        "volumes. Use symmetric uniport without glucose competition "
        "and illustrative 1/T saturated turnover as for GLUT9."
    )
    carrier: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    glc_i: Stock = reads_amount(U)
    glc_o: Stock = reads_amount(U)
    fru_i: Stock = reads_amount(U)
    fru_o: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(85.5 * U, within=(0.001, 1000))
    # One outward-facing site for all three hexoses (PMID 8457197), so
    # every pool on either face enters the one denominator.
    _rate = turnover * carrier / (
        km + alpha + beta + bath + glc_i + glc_o + fru_i + fru_o
    )
    export_a = cycle(rate=_rate * alpha, per_cycle=[move(1, alpha, bath)], publish_extent=True)
    export_b = cycle(rate=_rate * beta, per_cycle=[move(1, beta, bath)], publish_extent=True)
    return_a = cycle(rate=_rate * bath / 3, per_cycle=[move(1, bath, alpha)], publish_extent=True)
    return_b = cycle(rate=_rate * bath * 2 / 3, per_cycle=[move(1, bath, beta)], publish_extent=True)
    export_glc = cycle(rate=_rate * glc_i, per_cycle=[move(1, glc_i, glc_o)], publish_extent=True)
    return_glc = cycle(rate=_rate * glc_o, per_cycle=[move(1, glc_o, glc_i)], publish_extent=True)
    export_fru = cycle(rate=_rate * fru_i, per_cycle=[move(1, fru_i, fru_o)], publish_extent=True)
    return_fru = cycle(rate=_rate * fru_o, per_cycle=[move(1, fru_o, fru_i)], publish_extent=True)


carrier = cell.stock(cytosol, "basolateral_glut2", U)
bath = cell.stock(cytosol, "interstitial_galactose", U)
# Glucose uses the bath pool l08_trarg1 declares, so the exit meets the
# GLUT1 and GLUT4 entry rather than a second extracellular compartment.
# Fructose has no bath pool anywhere, so one is declared here.
interstitial_fructose = cell.stock(cytosol, "interstitial_fructose", U)
route = IntestinalGalactose(carrier=carrier, alpha=galactose, beta=beta, bath=bath,
                            glc_i=glucose, glc_o=glucose_out,
                            fru_i=fructose, fru_o=interstitial_fructose)
parts: tuple[Component, ...] = (
    route, Access(pool=beta).named("beta_galactose_access"),
    Access(pool=bath).named("interstitial_galactose_access"),
    Access(pool=interstitial_fructose).named("interstitial_fructose_access"),
    synthesis(carrier, 0 * U / T, source="Optional enterocyte pulse without further insertion."),
    degradation(carrier, 0.1 / T, source="Borrow SGLT1 10 T membrane residence."),
)
# The bath pools start empty: no interstitial sugar in the reference
# scenario, not an unknown amount.
start: dict[Stock, Quantity] = {carrier: 0 * U, bath: 0 * U, interstitial_fructose: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_glut2_carrier_access"),
)

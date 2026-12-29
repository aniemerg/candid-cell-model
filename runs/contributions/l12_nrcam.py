"""Q92823, PMID 14602817. In developing peripheral nerve NrCAM
precedes channel clustering and affects its timing locally. PMC1424668
supports early Nav1.2 at nascent nodes. Select an axonal ANK3 pulse
with epithelial CDH1 inputs off.

UPB-Q6ZMI3-Q92823 replaces the earlier assumed permissive glial
contact with explicit gliomedin. PMID 16039564 (Eshed et al. 2005,
Neuron; rat Schwann cell and neuron cultures) identified gliomedin as
a glial ligand of both neurofascin and NrCAM. Gliomedin knockdown
prevented node formation and soluble gliomedin alone induced nodal
sodium channel clusters. PMID 27616481 reports human GLDN variants
that lose surface delivery and NF186 binding. Axonal NrCAM now has to
be captured by contact gliomedin (l04_gldn ligand) before it anchors
ANK3, so nodal Nav1.2 clustering needs a gliomedin pulse, and NrCAM
and NF186 compete for the same finite contact gliomedin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_gldn import ligand
from runs.contributions.l06_ank3 import ank3
from runs.contributions.l08_nav12 import Nav12Pulse, ready, sodium_in, sodium_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GliomedinCapture(Component):
    source = (
        "PMID 16039564. No affinity or rate was measured for the NrCAM "
        "contact. Borrow the l04_gldn NF186 values, 1/(U T) capture at "
        "unit partners and 2 T retention, so the two adhesion molecules "
        "differ by supply alone. Assume one NrCAM per gliomedin binding "
        "equivalent and that NrCAM and NF186 exclude each other on it. "
        "Capture is reversible until ANK3 anchors the pair."
    )
    ligand: Stock = reads_amount(U)
    adhesion: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * ligand * adhesion,
                 per_cycle=[spend(1, ligand), spend(1, adhesion), form(1, held)],
                 publish_extent=True)
    leave = cycle(rate=escape * held,
                  per_cycle=[spend(1, held), form(1, ligand), form(1, adhesion)])


class NodalRecruitment(Component):
    source = (
        "Use one ANK3 and one NrCAM per cluster site and capture one "
        "ready trimer per site. This is local capacity, without assigning "
        "simultaneous contacts on an individual ankyrin. Borrow l06_ank3 "
        "1 T binding at unit partners and 4 T unoccupied site lifetime. "
        "Assume stable clusters after capture through the gating pulse."
    )
    adhesion: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    clustered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    anchor = cycle(rate=binding * adhesion * scaffold,
                   per_cycle=[move(1, adhesion, site), spend(1, scaffold)])
    separate = cycle(rate=release * site,
                     per_cycle=[move(1, site, adhesion), form(1, scaffold)])
    cluster = cycle(rate=docking * site * channel,
                    per_cycle=[move(1, channel, clustered), spend(1, site)], publish_extent=True)


free, site, clustered, opened, late = states = tuple(cell.stock(cytosol, label, U) for label in (
    "axonal_nrcam", "nrcam_ank3", "nodal_nav12_ready", "nodal_nav12_open", "nodal_nav12_late",
))
held = cell.stock(cytosol, "axonal_nrcam_gldn", U)
parts: tuple[Component, ...] = (
    GliomedinCapture(ligand=ligand, adhesion=free, held=held).named("l01b_gldn_nrcam_capture"),
    Access(pool=held).named("nrcam_gldn_access"),
    NodalRecruitment(adhesion=held, scaffold=ank3, site=site, channel=ready, clustered=clustered),
    Access(pool=ank3).named("free_ank3_access"),
    Access(pool=site).named("nrcam_site_access"),
    Access(pool=ready).named("nav12_surface_access"),
    Nav12Pulse(ready=clustered, opened=opened, late=late, outside=sodium_out,
               inside=sodium_in).named("nodal_nav12_pulse"),
)
# Compare nodal fraction of sodium entry at fixed surface delivery.
# Keep identical gating. Each nodal state retains a trimer and site.
# Held, site and every nodal state each retain one gliomedin equivalent
# and one NrCAM. Add them to the l04_gldn ligand balance.
# The gliomedin step is implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, held)}

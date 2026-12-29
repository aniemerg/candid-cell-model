"""Resolve Human-GEM MAR07737 and MAR05332 via vesicle fusion.

MAR07736. PMID 23919636, purified VGAT transports beta-alanine
with voltage dependence and accompanying chloride flux. Maintain
permissive voltage and chloride as in l11_vgat. Treat a displaced
acid unit as an effective energetic cost, not measured coupling.
Compare CARNS1 substrate and acid recovery with varying glycine
supply. Beta-alanine passes through the vesicle before bath gain.

MAR07681. For a separate cholinergic pulse use l11_vacht VAChT
loading (RHEA:72891) followed by the shared fusion hazard. Count
two displaced protons per ester and ATP only through recovery.
At full recovery three loaded esters therefore account for 1.8
ATP equivalents on average instead of the rounded GEM two.
Compare extracellular ACHE turnover as available SYT1 varies.
One ester leaves the vesicle per bath gain before hydrolysis,
binding or reuptake. No obligatory release with other cargos.

For an excitatory terminal supply a VGLUT cohort instead of VGAT.
Follow external glutamate through receptor binding or EAAT uptake.
Assume either population samples the same fusion hazard. Do not
infer obligate co-packaging. VGLUT and VGAT draw on a common
proton pool and share its V-ATPase, so omit the lumped ATP charges.

At matched VGAT loading compare bath glycine, GlyT2 uptake and GAT1
recovery with and without ready SYT1. Each lost cargo unit appears in
its own bath until bound or recaptured. No fixed GABA:glycine ratio.
VGAT already spends lumen protons, with ATP charged by VesicleRecovery
(3 per 10 equivalents, close to the lumped 1 per 3 in the model).
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_grin1 import glycine
from runs.contributions.l08_taut import outside
from runs.contributions.l08_vglut1 import loaded
from runs.contributions.l11_eaat2 import outside as glutamate_out
from runs.contributions.l11_ston2 import ready, assembled
from runs.contributions.l11_vacht import loaded as ester
from runs.contributions.l11_chrne import ligand
from runs.contributions.l11_vgat import loaded_gaba, loaded_gly


from runs.contributions import l11_vgat as vgat
from runs.contributions.l05_cndp1 import beta as beta_out
from runs.contributions.l12_upb1 import beta
from runs.nuclear_inventory import cell


class BetaLoading(Component):
    source = (
        "Give GABA and glycine first access at l11_vgat reference "
        "occupancies. Assume the same 5 U half-scale as glycine and "
        "match loading at 2/T per carrier per unit lumenal acid."
    )
    active: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    rate = parameter(2 / (U * T), nonnegative=True)
    half = parameter(5 * U, within=(0.001, 1000))
    _free = active * (1 * U) / (1 * U + gaba + 0.2 * gly)
    load = cycle(rate=rate * _free * acid * cyt / (half + cyt),
                 per_cycle=[move(1, cyt, local), move(1, acid, spent)], publish_extent=True)


class VesicleRelease(Component):
    source = (
        "Jonas et al., Science 1998, spinal mixed inhibitory synapses, "
        "doi:10.1126/science.281.5375.419. Borrow co-release qualitatively. "
        "Assume well mixed vesicular cargo over 1 U of vesicle sites. "
        "Use l11_ston2.SensorFusion encounter law divided by this amount "
        "as the fractional emptying hazard. SensorFusion alone moves "
        "sensor and SNAREs. Instant discharge and pore closure implicit."
    )
    sensor: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    external_gly: Stock = reads_amount(U)
    external_gaba: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    cleft: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    sites = parameter(1 * U, within=(0.001, 1000))
    _hazard = encounter * sensor * trans * signal / (1 * U + signal) / sites
    release_beta = flow(source=b, target=bo, rate=_hazard * b, publish_total=True)
    release_ach = flow(source=ester, target=cleft, rate=_hazard * ester, publish_total=True)
    release_glutamate = flow(source=glutamate, target=bath, rate=_hazard * glutamate, publish_total=True)
    release_gly = flow(source=gly, target=external_gly, rate=_hazard * gly, publish_total=True)
    release_gaba = flow(source=gaba, target=external_gaba, rate=_hazard * gaba, publish_total=True)


stored = cell.stock(vgat.vesicle, "beta_alanine", U)
parts: tuple[Component, ...] = (
    BetaLoading(active=vgat.active, gaba=vgat.inside, gly=vgat.glycine, cyt=beta, local=stored,
                acid=vgat.acid, spent=vgat.displaced),
    VesicleRelease(glutamate=loaded, bath=glutamate_out, sensor=ready, trans=assembled, signal=calcium,
                      gly=loaded_gly, gaba=loaded_gaba, external_gly=glycine, external_gaba=outside,
                      ester=ester, cleft=ligand, b=stored, bo=beta_out),
)
start: dict[Stock, Quantity] = {stored: 0 * U}

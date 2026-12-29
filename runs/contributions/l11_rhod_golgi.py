"""RhoD on the Golgi membrane, and the exchange step that closes its cycle.

R-HSA-9693243 (Reactome human release 99, RHOD GTPase cycle) is a
BlackBoxEvent for RHOD (O00212) translocating to the Golgi membrane; its own
references PMID 25746724 and PMID 23087206 are taken from the packet as data.

  PMID 25746724 (Blom, Reis, Nehru, Blom, Gad, Aspenstrom, Exp Cell Res
  2015 333:208-219): RhoD is a Golgi component, and depleting it slows
  anterograde transport from the ER to the plasma membrane. That is the
  measured content here: the localization, in human cells, not a rate.
  PMID 23087206 (Gad et al., Mol Biol Cell 2012) is the effector work
  l02_rhod_whamm already carries.

What this adds, and what it repairs. The cell has RhoD-GTP acting on DIAPH2
(l11_rhod) and on WHAMM and Arp2/3 (l02_rhod_whamm), and l11_rhod
hydrolyzes the active pool to rhod_gdp while releasing one phosphate. That
GDP form was a terminal sink: nothing reloaded it, so RhoD ran down to the
inactive form and both effector routes lost their input with no process
accounting for it. The Golgi membrane is where this module puts the missing
exchange, which closes the cycle:

  endosomal_rhod_gtp -> rhod_gdp        hydrolysis, owned by l11_rhod
  rhod_gdp          <-> golgi_rhod_gdp  membrane partition, here
  golgi_rhod_gdp     -> golgi_rhod_gtp  exchange at the membrane, here
  golgi_rhod_gtp    <-> endosomal_rhod_gtp  release of the active form, here

Opposing changes and what another component sees. The event's translocation
is the active leg: endosomal_rhod_gtp falls while golgi_rhod_gtp rises, and
RhoD held on the Golgi is outside the DIAPH2 activation gate of l11_rhod and
the WHAMM pairing of l02_rhod_whamm until it comes off, which is the same
treatment l02_rhod_whamm gives RhoD held by WHAMM. In the other direction
the Golgi delivers active RhoD back to that shared pool, so those two
effector routes are what uses the delivered cargo. Exchange spends one
shared GTP and returns one shared GDP (l10_cyclase), pools with their own
allocation policies and many other clients, so closing this cycle is a real
debit and not bookkeeping.

Phosphate accounting. l11_rhod releases a free phosphate when the active
form hydrolyzes, so loading here consumes a free GTP and returns the
displaced GDP separately instead of converting one free nucleotide into the
other, which is the collapsed convention of l08_bloc3. Over one full turn
the cell spends one GTP and gains one GDP and one phosphate, which is the
hydrolysis the cycle performs. Each RhoD state carries exactly one bound
nucleotide, as l11_rhod counts it.

This changes the default cell. rhod_gdp forms from the first step, since
endosomal_rhod_gtp starts at 1 U and hydrolyzes at 0.2/T, and the exchange
cohort here rests at 1 U, so active RhoD is now sustained instead of running
down and the shared GTP pool carries the cost. Runs of l11_rhod and
l02_rhod_whamm will differ from before in their later intervals.

Suggested comparison, not run here: vary the Golgi exchange cohort between
0 and 1 U and follow active RhoD, Arp2/3 on filament sides, the paused beta1
endosome cohort and free GTP.

Values. Measured and not mapped: hepatocyte RHOD half-lives 22.02 and
20.379 h in two replicates (PMID 29449567 Data 2 row 7343), whole-cell
gene-level values with no mapping to T, so no RhoD loss is added here and
the pulse stays the finite one l11_rhod supplies, matching the note in
l02_rhod_whamm. Borrowed: 1/(U U T) exchange at unit factor, substrate and
donor from l08_bloc3, itself on the l10_cyclase incremental exchange scale;
1/T association and 0.5/T release for the membrane partition, the common
1 T encounter and 2 T residence scale of this cell. Assumed: the exchange
factor for RhoD is not identified in these sources, so
golgi_active_rhod_exchange is an effective Golgi-membrane cohort whose fixed
1 U rest level absorbs the unknown GEF identity, its recruitment and any GDI
release of the extracted GDP form; the partition is first order in each
direction with no Golgi site counted, which absorbs the prenylation-
dependent targeting determinant that the source does not resolve; both
nucleotide states partition at the same rates, since no partition
coefficient was measured for either; the anterograde transport role the
source reports is named but not wired, because the COPII budding and
surface delivery steps belong to l11_copii and its cargo owners and no rate
for a RhoD dependence is available. That link is the open next step, left to
its owner, and is unknown here rather than zero.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_rhod import loaded, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembranePartition(Component):
    source = (
        "PMID 25746724 RhoD at the Golgi in human cells. No partition "
        "coefficient or targeting determinant is resolved, so both "
        "directions are first order with no Golgi site counted. Borrow the "
        "1 T association and 2 T residence this cell uses for such "
        "contacts. The bound nucleotide travels with the protein."
    )
    soluble: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    onto = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    attach = flow(source=soluble, target=membrane, rate=onto * soluble)
    leave = flow(source=membrane, target=soluble, rate=off * membrane)


class GolgiExchange(Component):
    source = (
        "RHEA:19669 with PMID 25746724. Borrow the l08_bloc3 1/(U U T) "
        "exchange at unit factor, substrate and donor. The factor is read "
        "and retained; no RhoD GEF is named by the sources, so this cohort "
        "is effective. Spend one free GTP and return the displaced GDP "
        "separately, because l11_rhod releases the phosphate on hydrolysis."
    )
    factor: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=activity * factor * inactive * donor,
        per_cycle=[move(1, inactive, active), spend(1, donor), form(1, displaced)],
        publish_extent=True,
    )


membrane_gdp, membrane_gtp, factor = (
    cell.stock(cytosol, name, U) for name in (
        "golgi_rhod_gdp", "golgi_rhod_gtp", "golgi_active_rhod_exchange",
    )
)
parts: tuple[Component, ...] = (
    MembranePartition(soluble=resting, membrane=membrane_gdp).named("rhod_gdp_golgi_partition"),
    MembranePartition(soluble=loaded, membrane=membrane_gtp).named("rhod_gtp_golgi_partition"),
    GolgiExchange(factor=factor, inactive=membrane_gdp, active=membrane_gtp,
                  donor=gtp, displaced=gdp).named("golgi_rhod_exchange"),
    # Release to the cytosol and loading both draw on the membrane GDP form.
    Access(pool=membrane_gdp).named("golgi_rhod_gdp_access"),
    synthesis(factor, 0.1 * U / T, source="Assume a unit Golgi exchange cohort at steady state."),
    degradation(factor, 0.1 / T, source="Borrow the l10_cyclase illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {membrane_gdp: 0 * U, membrane_gtp: 0 * U, factor: 1 * U}

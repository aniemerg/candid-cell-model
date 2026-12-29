"""Q8IWT3 CUL9 and Q96AC1 FERMT2 (kindlin-2). The step behind the
reported negative effect is ubiquitin-dependent disposal: the active
CUL9-RBX1 ligase tags free kindlin-2 for the proteasome. What changes
downstream is every route that draws on the free pool of l12_kindlin:
beta1 integrin activation there, migfilin recruitment and its filamin
bridge (l01_migfilin), the ILK link (l01_ilk_beta1), the talin head
route (l01_talin_head) and the PIP3 localization of kindlin-2.

Record and reading. PMID 35469017 is the record for this signed edge.
It was not read here, because the literature service was unavailable
at the time of writing, so only its direction, as the record states
it, is used. The mechanism written is this cell's standard
cullin-RING route, the one l09_cul9 already runs for survivin: one
precharged donor package per client at the shared Tagging coefficient.
Borrowed, not measured: that chain for this client. Assumed: only the
free pool is exposed, with integrin-bound, migfilin-bound and
membrane-localized kindlin-2 protected, as l09_cul9 protects assembled
survivin complexes.

Joined to work landed in parallel. l12_smurf1_kindlin already retires
kindlin-2 through SMURF1 and owns the shared proteasome-bound pool and
the peptide equivalents. This file adds a second ligase onto that same
chain rather than a second chain: CUL9 makes its own tagged pool, and
that pool is delivered into the l12_smurf1_kindlin proteasome stock,
whose Process step clears both. So the two ligases compete for free
kindlin-2, for the donor packages and for proteasome capacity, and the
peptide total counts both routes once.

The ligase is the active CUL9-RBX1 site pool of l09_cul9, shared with
the survivin route; nothing here changes the neddylation cycle that
makes it. Off until a CUL9 pulse is supplied.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_cul9 import active
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, free as slots
from runs.contributions.l12_kindlin import free as kindlin
from runs.contributions.l12_smurf1_kindlin import busy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


# Owned here: the CUL9-tagged pool only. Free kindlin-2 keeps its owner
# and policy (kindlin2_available_access in l12_kindlin). The
# proteasome-bound pool and the peptide equivalents keep their owner,
# l12_smurf1_kindlin, which also runs the one Process step on them, so
# none is added here. Active CUL9 sites, donor packages and free
# proteasomes keep their owners and policies.
tagged = cell.stock(cytosol, "cul9_tagged_kindlin2", U)
parts: tuple[Component, ...] = (
    Tagging(ligase=active, donor=donor, client=kindlin, tagged=tagged).named("l01_cul9_kindlin2"),
    Delivery(extracted=tagged, available=slots, occupied=busy).named("l01_deliver_cul9_kindlin2"),
    Access(pool=tagged).named("l01_cul9_tagged_kindlin2_access"),
)
start: dict[Stock, Quantity] = {tagged: 0 * U}

"""CPX-6033 leaves copy counts unknown. Use one each from CPX-26417
and the E/F/G, D1/D2 and B/D3 grouping of PMC1410806. Model one
RNA-specific SMN commitment with five Sm subunits, then ring closure
by shared B/D3. Assume rapid nuclear delivery before SNU13 engagement.
Use one illustrative ATP per assembly as in l01_smn. Supply a separate
D1/D2 and RNA pulse, excluding earmarked U1 partners.

PMID 20513430 and PMID 11714716. Resolve Gemin5 presentation
to the preloaded SMN complex. This is a
functional handoff, without requiring an isolated Gemin5:SmE
dimer. Assume Gemin5 release on commitment. Count presented in
both Gemin5 and U4 totals and compare U2 presentation at matched
Gemin5 with or without the additional U4 pulse.

PMIDs 21816274 and 31799625. Represent the RNA-free 7S core
within an SMN slot. Gemin2 holds the D1/D2/F/E/G pentamer before
RNA delivery. Count loaded and bound in both SMN and SmF totals.
When U4 is delayed, reversible loading competes with U1 for both.

Compare matched E/F/G and B/D3 with and without U4 RNA and D1/D2
for U1 completion and U4 demand on shared SNU13. Count the committed
intermediate in SMN and five-subunit totals. Every completion retains
all seven subunits on one U4. SMN returns before closure.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_smn import smn
from runs.contributions.l04_ddx20 import gemin5
from runs.contributions.l04_u4_snu13 import core
from runs.contributions.l06_snrpb import dimer
from runs.contributions.l06_snrpf import trimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class U4SmRing(Component):
    source = "Split 1 T capture across loading and RNA binding at unit partners. Assume 2 T residence before escape."
    carrier: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    machine: Stock = reads_amount(U)
    efg: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    # PMID 31799625, reconstituted Sm assembly. RNA accommodation
    # displaces Gemin2/SMN and makes room for B/D3. No direct
    # Gemin2-B dimer inferred. Compare limiting B/D3 for waiting
    # U4 versus SMN availability for U1 and U2. Charge the original
    # effective ATP at handoff, not as intrinsic Gemin2 catalysis.
    waiting: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Match U2 1 T recognition at 0.25 U Gemin5.
    recognition = parameter(4 / (U * T), nonnegative=True)
    present = cycle(rate=recognition * rna * carrier,
                    per_cycle=[move(1, rna, presented), spend(1, carrier)])
    loading = parameter(2 / (U * U * T), nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    preload = cycle(rate=loading * machine * efg * early,
                    per_cycle=[move(1, machine, loaded), spend(1, efg), spend(1, early)])
    unload = cycle(rate=escape * loaded,
                   per_cycle=[move(1, loaded, machine), form(1, efg), form(1, early)])
    # Split the prior 1 T unit-input delay equally.
    handoff = parameter(2 / (U * T), nonnegative=True)
    closure = parameter(2 / (U * T), nonnegative=True)
    commit = cycle(rate=capture * loaded * presented,
                   per_cycle=[move(1, presented, bound), form(1, carrier), spend(1, loaded)])
    accommodate = cycle(rate=handoff * bound * atp,
                        per_cycle=[move(1, bound, waiting), move(1, atp, adp),
                                   form(1, pi), form(1, machine)], publish_extent=True)
    close = cycle(rate=closure * waiting * late,
                  per_cycle=[move(1, waiting, product), spend(1, late)], publish_extent=True)


early = cell.stock(cytosol, "sm_d1_d2_pair", U)
rna = cell.stock(cytosol, "u4_exported_rna", U)
presented = cell.stock(cytosol, "gemin5_pre_u4", U)
waiting = cell.stock(cytosol, "u4_five_sm_after_gemin2", U)
loaded = cell.stock(cytosol, "smn_gemin2_five_sm_before_u4", U)
bound = cell.stock(cytosol, "smn_u4_five_sm", U)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("u4_7s_access"),
    Access(pool=trimer).named("sm_efg_access"),
    Access(pool=gemin5).named("gemin5_precursor_access"),
    U4SmRing(carrier=gemin5, presented=presented, machine=smn, efg=trimer, early=early, late=dimer, rna=rna, bound=bound,
             loaded=loaded, waiting=waiting, product=core, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (early, rna, presented, loaded, bound, waiting)}



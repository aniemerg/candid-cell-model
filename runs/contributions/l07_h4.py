"""Four H4 positions compete for one finite nuclear acetyl-CoA allocation.

R03 Q92993, IDA 592844 and 593049–593052 support KAT5 activity on H4K16
and membership in NuA4. Assume the local association signal scales the
accessible fraction of active KAT5, without a direct YEATS4 effect.
CPX-722 ComplexTab 239 (ECO:0005547) GO:0043997 and aliases support
H4K12 writing by ING5:JADE2:HBO1:MEAF6, stoichiometries unresolved.
NAR 49 (2021) 8037, Fig. 1, nucleosome assays with HEK293T-derived
complexes motivate a JADE-associated active enzyme rather than free HBO1.

R03 CPX-718 Description (inferred) includes K5, K8 and K12. PMC2570895
finds JADE1-dependent H4 activity in human HBO1 assays. Model an optional
ING4:JADE1:HBO1:MEAF6 cohort by supplying 1 U jade1_hbo1. Split its
initial capacity equally between K5 and K12. Omit K8 and retain K12 as
the only JADE2 output. This choice does not establish variant selectivity.

Four U each of K5, K12 and K16 count positions on the same hypothetical H4
cohort. Their joint distribution is unknown. Four U donor can cover one
full pass over either position, separate from the SAGA and cytosolic
allocations. Compare zero HBO1 activity with the joint case. All amounts
and rates are assumed. The normalized donor and KAT5 terms preserve the
original K16 rate at starting supply. K12 gets the same nominal rate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs import protein_turnover as pt
from runs.contributions.l07_nua4 import nua4_local
from runs.contributions.l05_pcaf989 import h4 as k8_free, h4ac as k8_ac
from runs.nuclear_inventory import cell, nucleus


class H4Writers(Component):
    source = "Q92993, CPX-722 and CPX-718. Low-occupancy mass action with protons buffered."
    local: Stock = reads_amount(U)
    msl: Stock = reads_amount(U)
    nsl: Stock = reads_amount(U)
    k8: Stock = reads_amount(U)
    k8ac: Stock = reads_amount(U)
    kat5: Stock = reads_amount(U)
    hbo1: Stock = reads_amount(U)
    jade1: Stock = reads_amount(U)
    k5: Stock = reads_amount(U)
    k5ac: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    k12: Stock = reads_amount(U)
    k12ac: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    k12_activity = parameter(0.3 / (U * T), nonnegative=True)
    jade1_activity = parameter(0.15 / (U * T), nonnegative=True)
    # PMID 16227571. Borrow KAT5 rate at unit local signal for intact MSL.
    msl_activity = parameter(0.3 / (U * T), nonnegative=True)
    _k16_rate = (activity * kat5 * (local / (1 * U)) + msl_activity * msl) * substrate * (donor / (4 * U))
    _k12_rate = (k12_activity * hbo1 + jade1_activity * jade1) * k12 * (donor / (4 * U))
    _k5_rate = jade1_activity * jade1 * k5 * (donor / (4 * U))
    # PMID 20018852. Allocate one MSL-equivalent capacity equally to K5 and K8.
    nsl_activity = parameter(0.15 / (U * T), nonnegative=True)
    _nsl5 = nsl_activity * nsl * k5 * (donor / (4 * U))
    _nsl8 = nsl_activity * nsl * k8 * (donor / (4 * U))
    # Let K5 compete with SMYD3. Only granted K5 writes spend donor.
    # Leave the original donor request ceiling unchanged for every input.
    donor_access = share(donor, capacity=_k16_rate + _k12_rate + _k5_rate + _nsl5 + _nsl8, grant=proportional)
    nsl5 = cycle(rate=_nsl5, per_cycle=[move(1, k5, k5ac), move(1, donor, coa)], publish_extent=True)
    nsl8 = cycle(rate=_nsl8, per_cycle=[move(1, k8, k8ac), move(1, donor, coa)], publish_extent=True)
    write_k5 = cycle(rate=_k5_rate, per_cycle=[move(1, k5, k5ac), move(1, donor, coa)],
                     publish_extent=True)
    acetylate = flow(source=substrate, target=product, rate=_k16_rate, publish_total=True)
    write_k12 = flow(source=k12, target=k12ac, rate=_k12_rate, publish_total=True)
    transfer = flow(
        source=donor, target=coa, rate=_k16_rate + _k12_rate, publish_total=True,
    )


assembled_msl = cell.stock(nucleus, "msl1_msl2_msl3_kat8", U)
assembled_nsl = cell.stock(nucleus, "assembled_kat8_nsl", U)
h4k16_free = cell.stock(nucleus, "h4k16_free", U)
h4k16_ac = cell.stock(nucleus, "h4k16_ac", U)
h4k12_free = cell.stock(nucleus, "h4k12_free", U)
h4k12_ac = cell.stock(nucleus, "h4k12_ac", U)
kat5 = cell.stock(nucleus, "active_nua4_kat5", U)
hbo1 = cell.stock(nucleus, "active_hbo1_jade2", U)
jade1_hbo1 = cell.stock(nucleus, "active_hbo1_jade1", U)
h4k5_free = cell.stock(nucleus, "h4k5_free", U)
h4k5_ac = cell.stock(nucleus, "h4k5_ac", U)
acetyl_coa = cell.stock(nucleus, "h4_acetyl_coa", U)
coa = cell.stock(nucleus, "h4_released_coa", U)
start: dict[Stock, Quantity] = {
    assembled_nsl: 0 * U, assembled_msl: 0 * U, jade1_hbo1: 0 * U, h4k5_free: 4 * U, h4k5_ac: 0 * U,
    h4k16_free: 4 * U, h4k16_ac: 0 * U, h4k12_free: 4 * U, h4k12_ac: 0 * U,
    kat5: 1 * U, hbo1: 1 * U, acetyl_coa: 4 * U, coa: 0 * U,
}
writer = H4Writers(
    nsl=assembled_nsl, k8=k8_free, k8ac=k8_ac,
    msl=assembled_msl, jade1=jade1_hbo1, k5=h4k5_free, k5ac=h4k5_ac,
    local=nua4_local, substrate=h4k16_free, product=h4k16_ac, kat5=kat5, hbo1=hbo1,
    k12=h4k12_free, k12ac=h4k12_ac, donor=acetyl_coa, coa=coa,
)
parts: tuple[Component, ...] = (
    writer,
    pt.synthesis(jade1_hbo1, 0 * U / T, source="No ongoing supply in the added pulse."),
    pt.degradation(jade1_hbo1, 0.1 / T, source="Match the assumed JADE2 lifetime."),
    *(pt.synthesis(s, 0.1 * U / T, source="Assume assembly balances initial loss.")
      for s in (kat5, hbo1)),
    *(pt.degradation(s, 0.1 / T, source="Assume a 10 T mean active lifetime.")
      for s in (kat5, hbo1)),
)

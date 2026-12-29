"""PMID 16087681 supports pICln association of LSM10 and LSM11
and delivery to SMN without obligatory symmetric dimethylation.
PMC10578488 reports in vitro methylation. Restrict this pulse to
the chaperone function and infer no modification-dependent kinetics.

Supply a cytosolic LSM10:11 dimer and exported U7 separately from
the nuclear LSM11 and U7 allotments. Borrow the U4 order and pool
RNA acceptance and SMN release into a single effective handoff.
Compare matched U4 and SmE:F:G with or without U7 precursors for
H4 cleavage and U4 commitment. Count one dimer through each held,
loaded, subcore and mature U7. Release pICln before RNA capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_picln_6s as supply, l04_snrpd3 as ring
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HistoneSmTransfer(Component):
    source = "Use pICln 6S grouping as a proxy. Assume 1 T at unit partners and 0.25 U SMN."
    adaptor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    efg: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    machine: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    subcore: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(4 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=capture * adaptor * dimer * efg,
                     per_cycle=[move(1, adaptor, held), spend(1, dimer), spend(1, efg)])
    deliver = cycle(rate=transfer * held * machine,
                    per_cycle=[move(1, machine, loaded), move(1, held, adaptor)])
    accept = cycle(rate=binding * loaded * rna,
                   per_cycle=[move(1, rna, subcore), move(1, loaded, machine)], publish_extent=True)


dimer, held, loaded, rna = (
    cell.stock(cytosol, key, U) for key in (
        "lsm10_lsm11", "picln_lsm10_lsm11_efg", "smn_lsm10_lsm11_efg", "exported_u7_rna",
    )
)
parts: tuple[Component, ...] = (
    HistoneSmTransfer(adaptor=supply.mep.adaptor, dimer=dimer, efg=supply.u4.trimer,
                      held=held, machine=supply.u4.smn, loaded=loaded, rna=rna, subcore=ring.subcore),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dimer, held, loaded, rna)}


# PMID 16087681 and PMC10578488. Treat the LSM10:11 heterodimer
# as an exchangeable input before capture by pICln. Borrow SmD1:D2
# unit-partner capture and residence times of 1 T and 2 T. Compare
# limiting LSM10 for U7 versus U4 allotment of pICln. Each cytosolic
# 11 enters only once and is distinct from the nuclear pulse.
ten = cell.stock(cytosol, "cytosolic_lsm10", U)
eleven = cell.stock(cytosol, "cytosolic_lsm11", U)
parts += (
    CapPartner(cap=ten, partner=eleven, occupied=dimer,
               association=1 / (U * T)).named("lsm10_lsm11_pair"),
    Access(pool=dimer).named("lsm10_lsm11_access"),
)
start.update({ten: 0 * U, eleven: 0 * U})

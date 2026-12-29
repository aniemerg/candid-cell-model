"""Track maintenance methylation by the already recruited DNMT1 pool.

P26358 GO:0140254 IDA 219450, PMID 29053958, reports RFTS recognition
and increased catalytic activity with doubly monoubiquitinated H3 in vitro.
Use only the H3K18ub/K23ub-bound cohort from l09_uhrf1. P26358 GO:0003886
and RHEA:13681 support methyl transfer. Assume K142me1 DNMT1 retains
catalytic competence and the bound tail is near hemimethylated DNA.
The optional substrate cohort counts CpG dyads with one missing methyl
group. Each completion consumes one SAM and keeps DNMT1 on the tail.

Supply e.g. 0.5 U hemimethylated dyads with a nuclear ubiquitin donor pulse.
Compare occupancy and completed dyads under different reader binding rates.
The free, protected and degradable protein stocks stay with l09_phf20l1.
Other DNMT1 recruitment modes and background methylation are untracked.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_kmt2a as donor, l09_uhrf1 as recruitment
from runs.nuclear_inventory import cell, nucleus


class Maintenance(Component):
    source = "P26358. Borrow the KMT2A effective scale at unit inputs, assuming dilute substrates."
    bound: Stock = reads_amount(U)
    hemi: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    methylate = cycle(
        rate=activity * bound * hemi * sam,
        per_cycle=[spend(1, hemi), spend(1, sam), form(1, full), form(1, sah)],
        publish_extent=True,
    )


hemi = cell.stock(nucleus, "hemimethylated_cpg_dyads", U)
full = cell.stock(nucleus, "maintained_cpg_dyads", U)
start: dict[Stock, Quantity] = {hemi: 0 * U, full: 0 * U}
maintenance = Maintenance(
    bound=recruitment.occupied, hemi=hemi, full=full, sam=donor.sam, sah=donor.sah,
)
parts: tuple[Component, ...] = (maintenance,)

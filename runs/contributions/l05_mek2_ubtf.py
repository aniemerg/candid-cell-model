"""PMIDs 11741541 and 16507361. ERK phosphorylates the first two
HMG boxes of UBF, changing rDNA chromatin and Pol I elongation.
Represent gene-body UBTF separately from promoter Ser484. MEK2
(P36507) acts upstream via cytosolic ERK2 and existing nuclear
exchange. Borrow l10_dusp7's effective MEK1 double-transfer law
for each kinase step. Keep ATP exchange rapid, buffer protons.

Assume optional active MEK2 and a finite rDNA-bound UBTF pulse.
At 1 U modified UBF add half the basal completion hazard to the
same elongating cohort. Each accelerated exit consumes a productive
complex and returns exactly one polymerase with one transcript.
No change to initiation and no turnover of DNA-bound UBTF within
this pulse. Hepatocyte half-lives are not used.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_dusp7 import active, erk2
from runs.contributions.l12_dusp1 import marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l07_sl1 import productive, pol1_free, pre_rrna
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class UBFElongation(Component):
    source = __doc__
    mek: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    ubf: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(plain, capacity=limit * plain, grant=proportional)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    increase = parameter(0.25 / (U * T), nonnegative=True)
    activate = cycle(rate=transfer * mek * plain * atp,
                     per_cycle=[move(1, plain, activated), move(2, atp, adp)])
    remodel = cycle(rate=transfer * nuclear * ubf * atp,
                    per_cycle=[move(1, ubf, modified), move(2, atp, adp)], publish_extent=True)
    accelerate = cycle(rate=increase * modified * engaged,
                       per_cycle=[spend(1, engaged), form(1, free), form(1, rna)],
                       publish_extent=True)


mek2 = cell.stock(cytosol, "active_mek2", U)
ubf = cell.stock(nucleus, "rdna_gene_body_ubtf", U)
modified = cell.stock(nucleus, "rdna_gene_body_ubtf_hmg_2p", U)
parts: tuple[Component, ...] = (
    UBFElongation(mek=mek2, plain=erk2, activated=active, nuclear=marked,
                  ubf=ubf, modified=modified, atp=atp_c, adp=adp_c, engaged=productive,
                  free=pol1_free, rna=pre_rrna),
    synthesis(mek2, 0 * U / T, source="No baseline supply for the optional active cohort."),
    degradation(mek2, 0.05 / T, source="Use MEK1 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {mek2: 0 * U, ubf: 0 * U, modified: 0 * U}

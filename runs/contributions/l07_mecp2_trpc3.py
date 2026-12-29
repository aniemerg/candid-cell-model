"""MeCP2 on the TRPC3 gene supplies DAG-gated channels in a neuron.

R-HSA-9005988. PMID 23027959 (Mecp2 mutant mice, hippocampal CA3
pyramidal neurons) identified Trpc3 as a MeCP2 target by chromatin
immunoprecipitation, found lower TRPC3 and TRPC6 message and
protein in mutant hippocampus, and found impaired currents and
dendritic calcium signals evoked by BDNF or by an activator of
diacylglycerol-sensitive TRPC channels. Mouse data, transferred in
direction only. The abstract gives no fold change or rate.

Surface TRPC3 in l08_trpc3 had no source. Add a TRPC3 gene cohort
that is absent by default and supplied only for a neuronal
comparison, as with the BDNF and MET cohorts. Free MeCP2 binds it
and only the bound state is followed as productive. MeCP2-
independent output is unknown, not zero. One subunit per completed
translation on shared ribosomes. Four subunits make one closed
surface homotetramer, by an effective first-order assembly and
delivery step that absorbs ER folding and trafficking. Add
first-order loss of closed surface channels at an assumed 20 T
lifetime so supply has a balance. TRPC6 is not included.

Free MeCP2 is the shared partner. It becomes limiting when
methylated CpGs, the BDNF promoter or the MET promoter hold it.
Compare the gene cohort with free MeCP2 high and low at a matched
BDKRB2-derived diacylglycerol pulse. Follow closed and conducting
TRPC3, sodium and calcium entry, and the pump load they add. One
MeCP2 per occupied gene, returned intact. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_mecp2 as reader, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l08_trpc3 import closed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Trpc3GeneCapture(reader.MethylSiteCapture):
    source = "PMID 23027959 for occupancy. Borrow 1 T capture at unit inputs and 2 T residence."


class Trpc3Output(MNTTemplate):
    source = "PMID 23027959 for direction. Borrow the background Pol II completion share and rapid export."


class TetramerDelivery(Component):
    source = (
        "PMID 29726814 homotetramer, as in l08_trpc3. Assume subunits are used at "
        "1/T, four per closed surface channel, with folding and delivery absorbed."
    )
    subunit: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    assembly = parameter(0.25 / T, nonnegative=True)
    assemble = cycle(rate=assembly * subunit, per_cycle=[spend(4, subunit), form(1, channel)],
                     publish_extent=True)


site, occupied = (cell.stock(nucleus, key, U) for key in ("trpc3_gene", "trpc3_gene_mecp2"))
message, inactive, engaged, subunit = (
    cell.stock(cytosol, "trpc3_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes", "subunit")
)
# Free MeCP2 keeps its one policy in l07_mecp2 and closed TRPC3 its one in
# l08_trpc3. Every other state here is drawn by one component.
parts: tuple[Component, ...] = (
    Trpc3GeneCapture(factor=reader.mecp2, site=site, occupied=occupied).named("l07_trpc3_mecp2_capture"),
    Trpc3Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("l07_trpc3_mecp2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_trpc3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=subunit).named("l07_translate_trpc3"),
    TetramerDelivery(subunit=subunit, channel=closed).named("l07_trpc3_tetramer_delivery"),
    degradation(closed, 0.05 / T, source="Assume a 20 T closed surface lifetime. Not measured here."),
)
# The gene cohort starts absent. Supply about 0.001 U for the comparison.
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, message, inactive, engaged, subunit)}

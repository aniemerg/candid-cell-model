"""P46777. PMID 37291423 structural work motivates one RPL5, RPL11
and 5S rRNA per particle. Treat their association as concerted.
For conditional TFIIIA-competent sites borrow l07_pol3 POLR3G
transcription with 1/T completion for the longer 5S transcript,
including trimming. Assume other assembly factors permissive.
Borrow RPL31 import and binding at unit inputs. Count one processed
28S/5.8S set with one 5S RNP per GTPBP4 substrate in this channel.
Other large-subunit routes retain implicit 5S. Assume surplus free
RNP retains one MDM2 with l06_pak1ip1 kinetics. Track MDM2-bound
and incorporated RNP separately. Allow two pool equivalents/T."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions import l07_pol3 as pol, l05_tex10 as rix
from runs.contributions.l06_pak1ip1 import Mdm2Retention, mdm


class FiveSAssembly(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    rpl11: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    rnp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    writing: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    partition = share(rnp, capacity=ceiling * rnp, grant=proportional)
    association = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * imported * rpl11 * rna,
                     per_cycle=[spend(1, imported), spend(1, rpl11), spend(1, rna), form(1, rnp)],
                     publish_extent=True)
    join = cycle(rate=capture * processed * rnp,
                 per_cycle=[spend(1, processed), spend(1, rnp), form(1, particle)],
                 publish_extent=True)


protein = cell.stock(cytosol, "free_rpl5", U)
imported = cell.stock(nucleus, "free_rpl5", U)
message = cell.stock(cytosol, "rpl5_mrna", U)
engaged = cell.stock(cytosol, "rpl5_ribosomes", U)
rpl11 = cell.stock(nucleus, "free_rpl11", U)
rna = cell.stock(nucleus, "5s_rrna", U)
rnp = cell.stock(nucleus, "5s_rnp", U)
bound = cell.stock(nucleus, "5s_rnp_mdm2", U)
sites = cell.stock(nucleus, "tfiiia_ready_5s_genes", U)
writing = cell.stock(nucleus, "5s_pol3g", U)
reaction = FiveSAssembly(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    rpl11=rpl11,
    rna=rna,
    rnp=rnp,
    bound=bound,
    sites=sites,
    writing=writing,
    processed=rix.processed,
    particle=rix.l06_gtpbp4.particle,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl5"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
    pol.PolIIITranscription(free=pol.pol3g, template=sites, engaged=writing,
                            opened=pol.ac.opened, closed=pol.ac.closed, precursor=rna,
                            completion=1 / T).named("transcribe_5s"),
    Mdm2Retention(available=mdm, partner=rnp, retained=bound).named("retain_mdm2_5s"),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    rpl11: 0 * U,
    rna: 0 * U,
    rnp: 0 * U,
    bound: 0 * U,
    sites: 0 * U,
    writing: 0 * U,
}

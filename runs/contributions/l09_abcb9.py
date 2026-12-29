"""Q9NP78 RHEA:14429. PMID 15863492 homodimeric TAPL transport,
Km 6.8 micromolar for the assayed nonapeptide. PMID 31417173 reports
97 micromolar for ATP in a separate assay. Neither concentration
directly determines an amount in U. Do not infer peptide length from
the ACTB parent-equivalent counter. Supply an optional eligible pulse
with one exposed N-terminal leucine per peptide. Q6P4A8 RHEA:84791,
PMID 40146846 reports lysosomal LyLAP digestion of hydrophobic membrane
fragments in human cells. Eligibility of this synthetic accounting
pulse is assumed, with no inference of specific TAPL coupling.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ppt1 import lumen
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeptideImport(Component):
    source = (
        "Assume independent 1 U half-responses and 1/T maximal import "
        "per dimer to match the terminal digestion scale. Count one "
        "ATP per formal RHEA event, ignoring uncoupled hydrolysis. "
        "Buffer protons and water. Borrow the low-load proteolysis "
        "law of l09_ppt1 without adding to its autophagic cargo counter."
    )
    dimer: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    plbd1: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half_atp = parameter(1 * U, within=(0.001, 1000))
    half_peptide = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    transport = cycle(
        rate=turnover * dimer * peptide / (half_peptide + peptide) * atp / (half_atp + atp),
        per_cycle=[spend(1, peptide), spend(1, atp), form(1, imported), form(1, adp), form(1, pi)],
    )
    digest = cycle(rate=cleavage * plbd1 * imported,
                   per_cycle=[spend(1, imported), form(1, leucine), form(1, residual)])


dimer = cell.stock(lysosome, "active_abcb9_dimer", U)
peptide = cell.stock(cytosol, "abcb9_eligible_peptides", U)
imported = cell.stock(lysosome, "abcb9_delivered_peptides", U)
plbd1 = cell.stock(lysosome, "active_plbd1", U)
residual = cell.stock(lysosome, "plbd1_shortened_peptides", U)
parts: tuple[Component, ...] = (
    PeptideImport(dimer=dimer, peptide=peptide, imported=imported, plbd1=plbd1,
                  residual=residual, leucine=lumen, atp=atp_c, adp=adp_c, pi=phosphate_c).named("abcb9_peptideimport"),
    synthesis(plbd1, 0.1 * U / T, source="Assume 1 U mature luminal enzyme at balance."),
    degradation(plbd1, 0.1 / T, source="Borrow local 10 T lifetime pending turnover data."),
    synthesis(dimer, 0.1 * U / T, source="Assume dimer delivery matching SLC38A9."),
    degradation(dimer, 0.1 / T, source="Borrow 10 T transporter lifetime."),
)
start: dict[Stock, Quantity] = {plbd1: 1 * U, residual: 0 * U, dimer: 1 * U, peptide: 0 * U, imported: 0 * U}

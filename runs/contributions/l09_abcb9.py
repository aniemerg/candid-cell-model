"""Q9NP78 RHEA:14429. PMID 15863492 homodimeric TAPL transport,
Km 6.8 micromolar for the assayed nonapeptide. PMID 31417173 reports
97 micromolar for ATP in a separate assay. Neither concentration
directly determines an amount in U. Do not infer peptide length from
the ACTB parent-equivalent counter. Supply an optional eligible pulse
with one tracked leucine equivalent per peptide.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ppt1 import lumen, protease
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
    protease: Stock = reads_amount(U)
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
    digest = cycle(rate=cleavage * protease * imported,
                   per_cycle=[spend(1, imported), form(1, leucine)])


dimer = cell.stock(lysosome, "active_abcb9_dimer", U)
peptide = cell.stock(cytosol, "abcb9_eligible_peptides", U)
imported = cell.stock(lysosome, "abcb9_delivered_peptides", U)
parts: tuple[Component, ...] = (
    PeptideImport(dimer=dimer, peptide=peptide, imported=imported, protease=protease,
                  leucine=lumen, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(dimer, 0.1 * U / T, source="Assume dimer delivery matching SLC38A9."),
    degradation(dimer, 0.1 / T, source="Borrow 10 T transporter lifetime."),
)
start: dict[Stock, Quantity] = {dimer: 1 * U, peptide: 0 * U, imported: 0 * U}

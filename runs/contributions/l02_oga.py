"""Cytosolic O-GlcNAc recycling, O60502 isoform 1, RHEA:48876.

PMID 11788610 reports 1.1 mM Km and 652 µmol/min/mg with pNP-GlcNAc.
Neither measures protein-site turnover. Use an illustrative accessible
serine cohort. OGT competes with ALG13 for UDP-GlcNAc. OGA returns
one free sugar to NAGK per hydrolyzed site, leaving UDP to the existing
nucleotide recharge route. Water buffered. Site count is conserved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l02_glycan import donor, udp
from runs.contributions.l09_hexb import sugar
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicGlcNAc(Component):
    source = (
        "Essentials of Glycobiology NBK453063, reversible modification "
        "by OGT and OGA. Assume matched 1/T site hazards at unit enzyme "
        "and donor, on the NAGK scale. No nuclear activity assigned."
    )
    writer: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    addition = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(rate=addition * writer * bare * donor,
                   per_cycle=[move(1, bare, modified), move(1, donor, nucleotide)],
                   publish_extent=True)
    hydrolyze = cycle(rate=removal * eraser * modified,
                      per_cycle=[move(1, modified, bare), form(1, released)],
                      publish_extent=True)


ogt = cell.stock(cytosol, "active_ogt", U)
oga = cell.stock(cytosol, "active_oga_isoform1", U)
site = cell.stock(cytosol, "ogt_available_serine", U)
marked = cell.stock(cytosol, "o_glcnac_serine", U)
parts: tuple[Component, ...] = (
    CytosolicGlcNAc(writer=ogt, eraser=oga, bare=site, modified=marked,
                    donor=donor, nucleotide=udp, released=sugar),
    *(part for enzyme in (ogt, oga) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady supply at 1 U."),
        degradation(enzyme, 0.1 / T, source="Borrow NAGK 10 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {ogt: 1 * U, oga: 1 * U, site: 0 * U, marked: 0 * U}


# OGA (UniProt O60502, RHEA:48876) supplies the cytosol pool read by CytosolicGlcNAc.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "OGA", oga, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

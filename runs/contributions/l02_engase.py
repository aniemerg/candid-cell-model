"""R-HSA-8853379. Separate ENGASE cleavage of free and attached glycans.

Q8NFI3 PMID 12114544 supports cytosolic free oligosaccharide processing.
PMID 25605922 found a competing protein route in mouse fibroblasts
lacking Ngly1. Represent that route only for accessible extracted
clients. Both reactions yield one GN1 chain. Only the free GN2 route
supplies GlcNAc for salvage. Bound-site hydrolysis leaves N-GlcNAc
on Asn and neither Asp nor free ammonium. Retain this protein class
without prescribing aggregation or eventual clearance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_ngly1 import free_glycan, unfolded
from runs.contributions.l09_hexb import sugar
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CytosolicCoreCleavage(Component):
    source = (
        "Use a shared competing substrate approximation with assumed "
        "1 U free glycan half scale and tenfold reduced access on "
        "protein to separate the normally minor route. Match "
        "NGLY1 unit turnover and allow two unit demands on extracted "
        "substrate. Buffer water. No mannose trimming in this step."
    )
    active: Stock = reads_amount(U)
    glycan: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    shortened: Stock = reads_amount(U)
    glcnac: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    free_half = parameter(1 * U, within=(0.001, 1000))
    attached_half = parameter(10 * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=limit * client, grant=proportional)
    _free = glycan / free_half
    _attached = client / attached_half
    _rate = turnover * active / (1 + _free + _attached)
    trim = cycle(rate=_rate * _free,
                 per_cycle=[move(1, glycan, shortened), form(1, glcnac)], publish_extent=True)
    divert = cycle(rate=_rate * _attached,
                   per_cycle=[move(1, client, remnant), form(1, shortened)], publish_extent=True)


active = cell.stock(cytosol, "active_engase", U)
remnant = cell.stock(cytosol, "extracted_n_glcnac_protein", U)
gn1 = cell.stock(cytosol, "free_high_mannose_gn1", U)
route = CytosolicCoreCleavage(active=active, glycan=free_glycan, client=unfolded,
                              remnant=remnant, shortened=gn1, glcnac=sugar)
# PMID 35579278 hepatocyte total 1.41e4 copies does not fix active U.
# ENGASE (UniProt Q8NFI3, GO:0033925) supplies the cytosol pool read by
# CytosolicCoreCleavage.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ENGASE", active, 0.1 * U / T,
    source='Assume balanced unit cytosolic delivery.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Match NGLY1 10 T lifetime."),
)
# Vary ENGASE at equal ERAD input. Compare NGLY1 delivery and NAGK
# salvage. Each GN1 formed accompanies one retained or free GlcNAc.
# Remnant counts in the client and tag totals.
start: dict[Stock, Quantity] = {active: 1 * U, remnant: 0 * U, gn1: 0 * U}
start.update(expression_birth.start)

"""Q16851 RHEA:19889. UDP-glucose replenishment after glycogen turnover.

PMID 31820119 apparent Km values for human UGP2 (UniProt), MgUTP
917 µM and glucose 1-P 404 µM. Use the PGM1 scale 100 µM/U. Assume
Mg saturation and one effective active cohort. Use free cytosolic UTP
rather than the glycan-specific UTP reserve. Each turnover transfers
one uridyl group to G1P and returns one PPi. GYS1, GALT and NUDT22
can now consume the same product. No mapping of hepatocyte protein
half-lives to T or inference of isoform fractions.

MAR08767, RHEA:14210. GALK1 supplies alpha-Gal1P. PMID 12626383
reports competitive inhibition of purified human UGP2 by Gal1P,
Ki 0.47 mM. Borrow that as an occupancy proxy at 100 micromolar/U,
retaining the original Glc1P Km from a different assay. Assume 5%
relative turnover for this secondary acceptor. UDP-galactose feeds
GALE without spending UDP-glucose at GALT.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l03_galt import gal1p, udp_galactose
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l10_glycogen import udp_glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class GlucoseUridylation(Component):
    source = (
        "Approximate independent substrate saturation and 1/T "
        "turnover as for PGM1. Restrict to low PPi forward transfer "
        "with buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    galactosyl: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    relative = parameter(0.05, nonnegative=True)
    _occupied = 1 + sugar / (4.04 * U) + alternative / (4.7 * U)
    _available = turnover * enzyme * nucleotide / (9.17 * U + nucleotide) / _occupied
    alternate = cycle(
        rate=relative * _available * alternative / (4.7 * U),
        per_cycle=[spend(1, alternative), spend(1, nucleotide),
                   form(1, galactosyl), form(1, diphosphate)], publish_extent=True,
    )
    activate = cycle(
        rate=_available * sugar / (4.04 * U),
        per_cycle=[spend(1, sugar), spend(1, nucleotide), form(1, product), form(1, diphosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ugp2", U)
reaction = GlucoseUridylation(
    enzyme=active, sugar=g1p, nucleotide=utp, product=udp_glucose, diphosphate=ppi,
    alternative=gal1p, galactosyl=udp_galactose,
)
# UGP2 (UniProt Q16851, RHEA:19889) supplies the cytosol pool read by GlucoseUridylation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "UGP2", active, 0.1 * U / T,
    source='Assume balanced maturation at 1 U active enzyme.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=gal1p).named("galactose_1_phosphate_access"),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
start.update(expression_birth.start)

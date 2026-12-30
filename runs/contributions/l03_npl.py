"""Q9BXD5 RHEA:23296 PMID 33895133. Choose free cytosolic
Neu5Ac after sialin release or NANP hydrolysis, before CMAS.
Trace return of the eight-carbon fragment through the human
GNE kinase domain (PMC3340156) to matrix-independent NANS.
R-HSA-4085217, PMIDs 22692205 and 33895133. Consider separately
an optional preloaded cytosolic Neu5Gc pool of external origin.
Humans lack functional CMAH. Retain its ManNGc product separately
without assuming equivalent GNE kinase recognition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.bridge_supply import assemble_supply
from runs.contributions.l01_nans import neu5ac, mannac6p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SialateCleavage(Component):
    source = (
        "Lump Schiff base turnover and rapid ManNAc ring equilibration. "
        "Forward, Mg-replete pulse. Borrow CMAS unit-input 1/T scale "
        "for each step. Recombinant human kinase specific activity "
        "2.6 units/mg does not set active-site turnover in U/T."
    )
    lyase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    glycolyl: Stock = reads_amount(U)
    manngc: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    # Assume equal apparent affinity and dilute slopes. Choose a
    # combined 1 U half response for sensitivity to mixed pulses.
    _available = cleavage * lyase * (1 * U) / (1 * U + acid + glycolyl)
    split_gc = cycle(
        rate=_available * glycolyl,
        per_cycle=[move(1, glycolyl, manngc), form(1, keto)], publish_extent=True,
    )
    split = cycle(
        rate=_available * acid,
        per_cycle=[move(1, acid, sugar), form(1, keto)], publish_extent=True,
    )
    recycle = cycle(
        rate=transfer * kinase * sugar * atp,
        per_cycle=[move(1, sugar, product), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_npl", U)
gne = cell.stock(cytosol, "active_gne", U)
mannac = cell.stock(cytosol, "mannac", U)
neu5gc = cell.stock(cytosol, "neu5gc", U)
manngc = cell.stock(cytosol, "manngc", U)
# At fixed Neu5Ac vary Neu5Gc. Both feed pyruvate, but only
# Neu5Ac feeds ManNAc recycling. Each split retains 8 + 3 carbons.
route = SialateCleavage(lyase=active, kinase=gne, acid=neu5ac, sugar=mannac,
                        glycolyl=neu5gc, manngc=manngc,
                        keto=pyruvate, atp=atp_c, adp=adp_c, product=mannac6p)
parts: tuple[Component, ...] = (
    route, Access(pool=neu5ac).named("free_neu5ac_access"),
    *(part for enzyme in (active, gne) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced unit site supply."),
        degradation(enzyme, 0.05 / T, source="Illustrative 20 T lifetime exceeds cleavage."),
    )),
)
# Vary NPL and compare CMP-Neu5Ac production at fixed sialin input.
# The Neu5Ac split makes one pyruvate and one ManNAc. Rebuilding Neu5Ac
# through GNE and NANS additionally consumes ATP and PEP.
start: dict[Stock, Quantity] = {active: 1 * U, gne: 1 * U, mannac: 0 * U,
                                neu5gc: 0 * U, manngc: 0 * U}


# Human NPL, UniProtKB 2026_04 Q9BXD5. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q9BXD5, RHEA:23296, reviewed subunit annotation.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
npl_assembly, expression_birth_npl = assemble_supply(
    parts, "NPL", active, cytosol, ((1, 1, 2), (2, 2, 4)),
    route="rapid", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="NPL precursor loss is illustrative. UniProtKB Q9BXD5 supports the assembly.",
)
parts = expression_birth_npl.parts
start.update(expression_birth_npl.start)

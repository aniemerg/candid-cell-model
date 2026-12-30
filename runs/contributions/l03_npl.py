"""Q9BXD5 RHEA:23296 PMID 33895133. Choose free cytosolic
Neu5Ac after sialin release or NANP hydrolysis, before CMAS.
Trace return of the eight-carbon fragment through the human
GNE kinase domain (PMC3340156) to matrix-independent NANS.
R-HSA-4085217, PMIDs 22692205 and 33895133. Consider separately
an optional preloaded cytosolic Neu5Gc pool of external origin.
Humans lack functional CMAH. Retain its ManNGc product separately
without assuming equivalent GNE kinase recognition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.oligomerization import Pair
from runs.contributions.l02_glycan import donor as udp_glcnac
from runs.bridge_supply import assemble_supply
from runs.contributions.l01_nans import neu5ac, mannac6p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GneAssembly(Component):
    """Keep one chain count across reversible dimer and tetramer formation."""

    source = (
        "Human GNE Q9Y223. PMID 17448495 supports reversible assembly and "
        "UDP-GlcNAc stabilization of tetramers. PMID 26980148 supports a "
        "tetramer of the human epimerase domain. Treat this as the active "
        "epimerase state. Other proposed higher forms remain unresolved. "
        "PMID 41099617 reports about 98-fold dimer-dimer affinity gain and "
        "34.6 micromolar substrate scale for human epimerase in vitro. "
        "Apply the observed factor to intact GNE. "
        "Assign this shift to slower dissociation alone. "
        "Use a hyperbolic approximation at 1 mM/U. Ligand sensing is "
        "nondepleting. Only epimerization consumes UDP-GlcNAc here. "
        "Borrow the NPL assembly timescale for unliganded association "
        "and dissociation. Neither absolute rate follows from affinity."
    )
    dimer: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    join = parameter(0.5 / (U * T), nonnegative=True)
    split = parameter(0.05 / T, nonnegative=True)
    donor_scale = parameter(0.0346 * U, within=(0.000001, 1000))
    _gain = 1 + 97 * donor / (donor_scale + donor)
    tetramerize = cycle(
        rate=0.5 * join * dimer * dimer,
        per_cycle=[spend(2, dimer), form(4, competent)], publish_extent=True,
    )
    dissociate = cycle(
        rate=split * competent / 4 / _gain,
        per_cycle=[spend(4, competent), form(2, dimer)], publish_extent=True,
    )


class SialateCleavage(Component):
    source = (
        "Lump Schiff base turnover and rapid ManNAc ring equilibration. "
        "Forward, Mg-replete pulse. Borrow CMAS unit-input 1/T scale "
        "for cleavage. Q9Y223 RHEA:23832. PMID 22343627 isolated human "
        "kinase Km 95 micromolar ManNAc and 4.4 mM ATP. Approximate "
        "separable saturation of intact enzyme at 1 mM/U for each. "
        "Assume a saturating ceiling of 1/T per competent chain. "
        "PMID 9305887 supports dimer kinase activity in rat liver. "
        "Assume equal kinase output per dimer or tetramer chain in humans "
        "and inactive free chains. CMP-Neu5Ac acts only on epimerization."
    )
    dimer: Stock = reads_amount(U)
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
    transfer = parameter(1 / T, nonnegative=True)
    mannac_half = parameter(0.095 * U, within=(0.000001, 1000))
    atp_half = parameter(4.4 * U, within=(0.000001, 1000))
    _kinase_sites = kinase + 2 * dimer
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
        rate=(transfer * _kinase_sites * sugar / (mannac_half + sugar)
              * atp / (atp_half + atp)),
        per_cycle=[move(1, sugar, product), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_npl", U)
# The original positive mature start is already assembled.
# Total GNE chains = gne_chain + 2 * gne_dimer + gne.
gne_chain = cell.stock(cytosol, "gne_assembly_chain", U)
gne_dimer = cell.stock(cytosol, "gne_assembly_2mer", U)
gne = cell.stock(cytosol, "active_gne", U)
gne_pair = Pair(unit=gne_chain, pair=gne_dimer, association=0.5 / (U * T),
                dissociation=0.05 / T).named("gne_assembly_make_2")
gne_assembly = GneAssembly(dimer=gne_dimer, competent=gne,
                           donor=udp_glcnac).named("gne_assembly_make_4")
mannac = cell.stock(cytosol, "mannac", U)
neu5gc = cell.stock(cytosol, "neu5gc", U)
manngc = cell.stock(cytosol, "manngc", U)
# At fixed Neu5Ac vary Neu5Gc. Both feed pyruvate, but only
# Neu5Ac feeds ManNAc recycling. Each split retains 8 + 3 carbons.
route = SialateCleavage(lyase=active, kinase=gne, dimer=gne_dimer,
                        acid=neu5ac, sugar=mannac,
                        glycolyl=neu5gc, manngc=manngc,
                        keto=pyruvate, atp=atp_c, adp=adp_c, product=mannac6p)
parts: tuple[Component, ...] = (
    route, Access(pool=neu5ac).named("free_neu5ac_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced unit site supply."),
    degradation(active, 0.05 / T, source="Illustrative 20 T lifetime exceeds cleavage."),
    gne_pair, gne_assembly,
    synthesis(gne_chain, 0.05 * U / T, source="Original GNE input now arrives as single chains."),
    # Each stock has one retirement and one allocation policy for competing
    # assembly, release and loss. Loss of a dimer retires both chains.
    *(part for pool in (gne_chain, gne_dimer, gne) for part in (
        degradation(pool, 0.05 / T, source="Apply original 20 T GNE lifetime to each form."),
        Access(pool=pool).named(pool.key.replace(".", "_") + "_access"),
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


# GNE uses the same expression selection as NPL. One chain from either
# the effective source or a completed translation enters the free pool.
# Do not supply the mature epimerase or the kinase separately.
start.update({gne_chain: 0 * U, gne_dimer: 0 * U})
expression_birth_gne = expression_sources.replace_supply(
    parts, "GNE", gne_chain, route="rapid", existing_message=True,
)
parts = expression_birth_gne.parts
start.update(expression_birth_gne.start)

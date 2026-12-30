"""P23378 RHEA:24304, human AMT P48728 and DLD P09622.
Separate the PLP-dependent GLDC reaction, THF-dependent transfer
and reoxidation of the H protein. Include mature lipoylated GCSH
and new dithiol sites from l03_lias after sulfur insertion.
Count DLD sites assigned to glycine cleavage outside other complexes.
Water, protons and retained PLP and FAD are implicit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.bridge_supply import assemble_supply
from runs.contributions.l01_nit2 import ammonium
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l07_shmt2 import glycine, thf, methylene
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycineCleavage(Component):
    source = (
        "Assume dilute forward processing with 1 T per stage at unit "
        "enzyme and substrate amounts, comparable to BCKDH arm cycling. "
        "Track a stable H protein pulse. No absolute copy-to-U mapping."
    )
    decarboxylase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    thf: Stock = reads_amount(U)
    methylene: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(
        rate=activity * decarboxylase * gly * oxidized,
        per_cycle=[move(1, oxidized, loaded), spend(1, gly), form(1, gas)], publish_extent=True,
    )
    transfer = cycle(
        rate=activity * transferase * loaded * thf,
        per_cycle=[move(1, loaded, dithiol), move(1, thf, methylene), form(1, nitrogen)],
        publish_extent=True,
    )
    regenerate = cycle(
        rate=activity * reductase * dithiol * nad,
        per_cycle=[move(1, dithiol, oxidized), move(1, nad, nadh)], publish_extent=True,
    )


active, amt, dld, oxidized, loaded, dithiol = (
    cell.stock(matrix, name, U) for name in (
        "plp_gldc", "active_amt", "gcs_dld", "lipoyl_gcsh",
        "aminomethyl_dihydrolipoyl_gcsh", "dihydrolipoyl_gcsh",
    )
)
route = GlycineCleavage(decarboxylase=active, transferase=amt, reductase=dld,
                        oxidized=oxidized, loaded=loaded, dithiol=dithiol, gly=glycine,
                        gas=co2, thf=thf, methylene=methylene, nitrogen=ammonium, nad=nad, nadh=nadh)
# Mathieson PMID 29449567 Data 2 row 7011 nondividing hepatocytes,
# mean of 208.447 and 233.437 h. Borrow l03_acsf2 10 min/T locally.
loss = 0.693147 / (220.942 * 6 * T)
parts: tuple[Component, ...] = (
    route, synthesis(active, loss * (1 * U), source="Assume unit mature GLDC balance."),
    degradation(active, loss, source="Hepatocyte GLDC proxy above."),
    # DLD supply and loss moved to l03_dld, which exchanges this cohort
    # with the free matrix pool shared with BCKDH and OADH.
    *(p for e in (amt,) for p in (
        synthesis(e, 0.05 * U / T, source="Balance unit assigned enzyme."),
        degradation(e, 0.05 / T, source="Assume 20 T mean lifetime."),
    )),
)
# At equal SHMT2 input vary GLDC and compare ALAS1 and MTHFD2L.
# H states gain one per LIAS event. CO2 made equals loaded plus transfers.
start: dict[Stock, Quantity] = {
    active: 1 * U, amt: 1 * U, dld: 1 * U, oxidized: 1 * U, loaded: 0 * U, dithiol: 0 * U,
}


# AMT (UniProt P48728, RHEA:16945) supplies the matrix pool read by GlycineCleavage.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "AMT", amt, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# Human GLDC, UniProtKB 2026_04 P23378. Use shared matrix delivery for a reviewed human
# transit-peptide annotation. TOM, TIM23-PAM and MPP passage are assumed.
# UniProtKB P23378, RHEA:24304, inferred by similarity.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
gldc_assembly, expression_birth_gldc = assemble_supply(
    parts, "GLDC", active, matrix, ((1, 1, 2),),
    route="matrix", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=1 / U, loss=0.025 / T,
    source="GLDC precursor loss is illustrative. UniProtKB P23378 supports the assembly.",
)
parts = expression_birth_gldc.parts
start.update(expression_birth_gldc.start)

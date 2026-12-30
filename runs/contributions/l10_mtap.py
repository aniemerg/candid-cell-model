"""Cytosolic MTAP and APRT recover the adenine moiety of MTA.

Q13126 RHEA:11852, human MTAP Km 5 µM MTA and 580 µM phosphate
(PMIDs 3091600, 8687427 per UniProt). Use independent occupancy at
assumed 100 µM/U as in l05_nmnat2. Rapid nucleocytosolic MTA and PRPP
exchange follows l11_putrescine and l01_rbks. Human APRT EC 2.4.2.7
returns AMP while spending one PRPP under low PPi. Keep sulfur in
methylthioribose phosphate, distinct from the new AMP ribose.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l04_dtwd2 import mta
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MethylthioSalvage(Component):
    source = (
        "MAR04085. Assume 1/T maximal turnover for each enzyme at "
        "permissive Mg. Use human APRT P07741 PRPP Km 8.9 µM and "
        "borrow ~2 µM adenine Km from the assay in PMID 1106266 "
        "at 100 µM/U. Approximate independent saturation. At matched "
        "MTA, compare NAMPT supply as PRPP falls below APRT Km."
    )
    phosphorylase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    adenine_km = parameter(0.02 * U, within=(0.001, 1000))
    prpp_km = parameter(0.089 * U, within=(0.001, 1000))
    split = cycle(
        rate=turnover * phosphorylase * substrate / (0.05 * U + substrate) * pi / (5.8 * U + pi),
        per_cycle=[spend(1, substrate), spend(1, pi), form(1, base), form(1, sugar)],
        publish_extent=True,
    )
    salvage = cycle(
        rate=activity * transferase * base / (adenine_km + base) * donor / (prpp_km + donor),
        per_cycle=[spend(1, base), spend(1, donor), form(1, product), form(1, released)],
        publish_extent=True,
    )


mtap = cell.stock(cytosol, "active_mtap", U)
aprt = cell.stock(cytosol, "active_aprt", U)
adenine = cell.stock(cytosol, "adenine", U)
mtr1p = cell.stock(cytosol, "methylthioribose_1_phosphate", U)
reaction = MethylthioSalvage(
    phosphorylase=mtap, transferase=aprt, substrate=mta, pi=phosphate_c,
    base=adenine, sugar=mtr1p, donor=prpp, product=amp, released=ppi,
)
parts: tuple[Component, ...] = (
    reaction,
    *(p for e in (mtap, aprt) for p in (
        synthesis(e, 0.05 * U / T, source="Assume steady 1 U delivery as for HPRT1."),
        degradation(e, 0.05 / T, source="Borrow HPRT1 active lifetime of 20 T."),
    )),
)
start: dict[Stock, Quantity] = {mtap: 1 * U, aprt: 1 * U, adenine: 0 * U, mtr1p: 0 * U}


# Human APRT, UniProtKB 2026_04 P07741. Release one free cytosolic chain per translation
# completion.
# UniProtKB P07741, RHEA:16609, reviewed subunit annotation.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
aprt_assembly, expression_birth = assemble_supply(
    parts, "APRT", aprt, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.025 / T,
    occupancy=0 / U, loss=0.01 / T,
    source="APRT precursor loss is illustrative. UniProtKB P07741 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)


# Human MTAP, UniProtKB 2026_04 Q13126. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q13126, RHEA:11852, reviewed subunit annotation, PMID 10404592, PMID 14705926,
# PMID 30860833, PMID 3091600.
# Count 3 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
mtap_assembly, expression_birth_mtap = assemble_supply(
    parts, "MTAP", mtap, cytosol, ((1, 1, 2), (1, 2, 3)),
    route="rapid", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=1 / U, loss=0.025 / T,
    source="MTAP precursor loss is illustrative. UniProtKB Q13126 supports the assembly.",
)
parts = expression_birth_mtap.parts
start.update(expression_birth_mtap.start)

"""A PRMT9-prepared SF3B2 cohort supplies the DDX42 route.

Q6P2P2 RHEA:48108. Human SAP145 experiments (PMID 25737013)
support R508 symmetric dimethylation and SMN recognition. Assume
SF3B4 associated with the supplied SF3B2 pulse. Model two successive
transfers with freely accessible monomethyl intermediate. Use rapid
nucleocytosolic SAM exchange as for PRMT5. Keep SMN-dependent delivery
conditional on this mark for this cohort only. Resolve further SF3b
assembly in l04_sf3b1 after nuclear handoff.

At matched additional SF3B2 and U2 core input compare 0.1 and 1 U
PRMT9. Track availability of SMN for U1 and nuclear SF3b for DDX42.
Include held in the SMN balance. Two SAH accrue per molecule reaching
the dimethyl state and one per molecule still monomethylated. Each
delivery extent accounts for one of the supplied SF3B2 units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_smn import smn
from runs.contributions.l04_sf3b1 import delivered
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sap145Transfer(SmTransfer):
    source = "Q6P2P2. Borrow PRMT5 per-transfer hazard of 1/T at 1 U enzyme and 4 U SAM."


class Sap145Delivery(Component):
    source = (
        "PMID 25737013. Assume one SMN slot per marked SAP145, "
        "1/T capture at unit SMN and 1 T residence like Sm assembly."
    )
    reader: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * reader * marked,
                 per_cycle=[spend(1, reader), spend(1, marked), form(1, held)])
    deliver = cycle(rate=transit * held,
                    per_cycle=[spend(1, held), form(1, reader), form(1, nuclear)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_prmt9", U)
plain = cell.stock(cytosol, "sf3b2_r508", U)
mono = cell.stock(cytosol, "sf3b2_r508_mma", U)
di = cell.stock(cytosol, "sf3b2_r508_sdma", U)
held = cell.stock(cytosol, "smn_sf3b2_sdma", U)
delivery = Sap145Delivery(reader=smn, marked=di, held=held, nuclear=delivered)
parts: tuple[Component, ...] = (
    delivery,
    Sap145Transfer(enzyme=active, donor=sam, spent=sah, substrate=plain, product=mono).named("sf3b2_first"),
    Sap145Transfer(enzyme=active, donor=sam, spent=sah, substrate=mono, product=di).named("sf3b2_second"),
    synthesis(active, 0.1 * U / T, source="Effective cytosolic production of active PRMT9."),
    degradation(active, 0.1 / T, source="Borrow PRMT5 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, plain: 0 * U, mono: 0 * U, di: 0 * U, held: 0 * U}


# PRMT9 (UniProt Q6P2P2, RHEA:48108) supplies the cytosol pool read by Sap145Transfer.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PRMT9", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

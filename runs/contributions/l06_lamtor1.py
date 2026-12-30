"""Q6IAA8. At equal ABHD3 output vary NMT1 and follow LAMTOR4:5
capture and ARL5B exchange. Use the supplementary LAMTOR1 cohort
with direct membrane delivery off. Each added anchor retains one
C14 and one representative C16 chain through assembly. Ligating
C14 costs ATP to AMP and PPi. Each acyl transfer recovers one CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l05_stearate import LongAcidActivation, ligase, coa, atp_c, amp, ppi
from runs.contributions.l08_lamtor3 import lamtor1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_abhd3 import myristate
from runs.contributions.l11_abhd17a import transferase, acyl_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MyristateSupply(LongAcidActivation):
    source = (
        "Assume P33121 accepts C14:0 in the shared long-chain pool. "
        "Borrow 1/(U³ T) low occupancy ligation from l06_acsl1_oleate."
    )


class AnchorMaturation(Component):
    source = (
        "PMID 34999170 human cell NMT1-dependent LAMTOR1 targeting. "
        "doi:10.1038/s41419-026-08558-8 human cell DHHC9 assignment. "
        "Extrapolate lipid chemistry only to a conditional normal cohort. "
        "Start at nascent acceptor, assume rapid Golgi access after "
        "N-myristoylation and lysosomal delivery after one S-acylation. "
        "Additional sites unresolved. Borrow DHHC9 0.5/(U² T) from "
        "l11_zdhhc18 for both reactions, transient acyl enzyme implicit."
    )
    nmt: Stock = reads_amount(U)
    dhhc: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    c14: Stock = reads_amount(U)
    c16: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    first = parameter(0.5 / (U * U * T), nonnegative=True)
    second = parameter(0.5 / (U * U * T), nonnegative=True)
    load = cycle(rate=first * nmt * precursor * c14,
                 per_cycle=[move(1, precursor, intermediate), move(1, c14, carrier)], publish_extent=True)
    deliver = cycle(rate=second * dhhc * intermediate * c16,
                    per_cycle=[move(1, intermediate, anchor), move(1, c16, carrier)], publish_extent=True)


nmt, c14, nascent, lipidated = states = tuple(cell.stock(cytosol, name, U) for name in (
    "active_nmt1", "myristoyl_coa", "nascent_lamtor1", "myristoylated_lamtor1",
))
parts: tuple[Component, ...] = (
    MyristateSupply(enzyme=ligase, acid=myristate, free=coa, acyl=c14, atp=atp_c, amp=amp, ppi=ppi),
    AnchorMaturation(nmt=nmt, dhhc=transferase, precursor=nascent, intermediate=lipidated,
                     anchor=lamtor1, c14=c14, c16=acyl_c, carrier=coa),
    # One policy for the shared myristoyl-CoA donor, declared with the stock in
    # its owner's file: the LAMTOR1 transfer above and the PRKG2 anchoring in
    # l11b_prkg2_myristoyl both spend it.
    Access(pool=c14).named("myristoyl_coa_access"),
    synthesis(nmt, 0 * U / T, source="Optional cytosolic NMT1 delivery."),
    degradation(nmt, 0.1 / T, source="Assume 10 T activity lifetime as for Ragulator."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# NMT1 (UniProt P30419, RHEA:15521) supplies the cytosol pool read by AnchorMaturation.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "NMT1", nmt, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

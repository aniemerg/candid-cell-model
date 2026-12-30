"""Human matrix WARS2 Q9UGM6 RHEA:24080.

PMID 10828066 recombinant enzyme apparent Km 27 micromolar Trp and
401 micromolar ATP. Assume 1 mM/U for both. No inferred effect of
m2G10 on charging or completion. WARS2 competes with TRMT11 while
the unmodified carrier is free. Follow each form through release
after an illustrative Trp demand on the existing Ser-extended peptide.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l03_ears2 import GluElongation
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_pus1_ser import extended
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l06_trmt11 import bare, marked
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrpCharging(Component):
    source = (
        "Assume unit half-saturation in combined free tRNA, buffered "
        "Mg, and 1/T saturated turnover on the elongation scale. "
        "Allow up to two pool equivalents per T for shared substrates."
    )
    enzyme: Stock = reads_amount(U)
    trp: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    amino = share(trp, capacity=ceiling * trp, grant=proportional)
    access = share(bare, capacity=ceiling * bare, grant=proportional)
    _activated = turnover * enzyme * trp / (0.027 * U + trp) * atp / (0.401 * U + atp)
    _rate = _activated / (1 * U + bare + marked)
    before = cycle(
        rate=_rate * bare,
        per_cycle=[spend(1, bare), spend(1, atp), spend(1, trp),
                   form(1, first), form(1, amp), form(1, ppi)], publish_extent=True,
    )
    after = cycle(
        rate=_rate * marked,
        per_cycle=[spend(1, marked), spend(1, atp), spend(1, trp),
                   form(1, second), form(1, amp), form(1, ppi)], publish_extent=True,
    )


class PeptideAccess(Component):
    source = "Share acceptors between the two Trp states at two unit elongation demands/T."
    peptide: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(peptide, capacity=ceiling * peptide, grant=proportional)


class TrpExtension(GluElongation):
    source = "Borrow EARS2 elongation kinetics and implicit GTP for both Trp carriers."


active, trp, first, second, product = (
    cell.stock(matrix, name, U) for name in (
        "active_wars2", "tryptophan", "charged_trp_before_m2g10",
        "charged_trp_m2g10", "trp_extended_peptide",
    )
)
route = TrpCharging(enzyme=active, trp=trp, bare=bare, marked=marked, first=first,
                    second=second, atp=atp_m, amp=amp, ppi=ppi).named("wars2_trpcharging")
parts: tuple[Component, ...] = (
    route, PeptideAccess(peptide=extended).named("wars2_peptideaccess"),
    *(TrpExtension(ribosomes=small, donor=loaded, free=free, acceptor=extended,
                   product=product).named(name)
      for loaded, free, name in ((first, bare, "trp_unmarked"), (second, marked, "trp_m2g10"))),
    synthesis(active, 0.05 * U / T, source="Balance unit mature WARS2 delivery."),
    degradation(active, 0.05 / T, source="Borrow TRMT11 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, trp: 0 * U, first: 0 * U, second: 0 * U, product: 0 * U}


# WARS2 (UniProt Q9UGM6, RHEA:24080) supplies the matrix pool read by TrpCharging.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "WARS2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

"""P09493, PMC3412031 NatB and tropomyosin, PMID 34230638 NatB
substrate recognition. Select cardiac alpha-tropomyosin homodimers.
Replace dimer input with twice the number of nascent chains. Compare
ACTC1 decoration and ALPK2 marking across NatB inputs. Count two
chains and two transferred acetyl groups in each downstream dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_actc1 import tropomyosin
from runs.contributions.l07_natb import InitiatorAcetylation, active, donor, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TropomyosinPriming(InitiatorAcetylation):
    source = (
        "Assume shared cytosolic NatB and borrow its ACTB 1/(U² T) "
        "transfer. Fold after acetylation with one acetyl-CoA per chain. "
        "Follow only the mature acetylated cohort through pairing."
    )


class CardiacCoil(Component):
    source = (
        "Assume stable coiled-coil formation after maturation. Select "
        "1 U dimer/T at 2 U identical chains with symmetry absorbed."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(0.25 / (U * T), nonnegative=True)
    pair = cycle(rate=association * chain * chain,
                 per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)


nascent = cell.stock(cytosol, "nascent_cardiac_tpm1", U)
mature = cell.stock(cytosol, "acetylated_cardiac_tpm1", U)
parts: tuple[Component, ...] = (
    TropomyosinPriming(natb=active, chain=nascent, folded=mature, acetyl=donor, released=coa),
    CardiacCoil(chain=mature, dimer=tropomyosin),
)
start: dict[Stock, Quantity] = {nascent: 0 * U, mature: 0 * U}

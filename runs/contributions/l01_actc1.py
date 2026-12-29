"""Build cardiac thin units from a separate ATP-bound ACTC1 cohort.

Compare the existing calcium gate and myosin ATP debit with matched
troponin and tropomyosin across ACTC1 inputs. Count seven actins and
bound adenylates per blocked or permissive unit. The actin nucleotide
enters on the supplied monomer and stays bound as ADP. Do not debit
soluble ATP again or draw from the ACTB cytoskeleton.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import blocked
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThinUnitAssembly(Component):
    source = (
        "P68032, RHEA:13065. PMID 3672117 supports ATP cleavage after "
        "polymerization followed by slower phosphate release. Assume "
        "rapid cleavage during elongation at available ends, 1 T mean "
        "incorporation and 2 T phosphate residence. Yamada et al. "
        "doi:10.1038/s41467-019-14008-1 motivates one tropomyosin dimer "
        "and one troponin complex per seven actins. Pool decoration at "
        "1 T per segment at unit partners. No turnover during this pulse."
    )
    monomer: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    tropomyosin: Stock = reads_amount(U)
    troponin: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    growth = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    extend = flow(source=monomer, target=immature, rate=growth * monomer)
    age = cycle(rate=release * immature, per_cycle=[move(1, immature, mature), form(1, pi)])
    decorate = cycle(
        rate=assembly * mature * tropomyosin * troponin / 7,
        per_cycle=[spend(7, mature), spend(1, tropomyosin), spend(1, troponin), form(1, unit)],
        publish_extent=True,
    )


monomer, immature, mature, tropomyosin, troponin = (
    cell.stock(cytosol, name, U) for name in (
        "atp_actc1", "polymer_actc1_adp_pi", "polymer_actc1_adp",
        "cardiac_tropomyosin_dimers", "available_cardiac_troponin",
    )
)
route = ThinUnitAssembly(monomer=monomer, immature=immature, mature=mature,
                         tropomyosin=tropomyosin, troponin=troponin, unit=blocked, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (monomer, immature, mature, tropomyosin, troponin)}

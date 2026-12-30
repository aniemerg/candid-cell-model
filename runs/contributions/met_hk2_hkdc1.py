"""Two conditional human hexokinases trap the same cytosolic glucose.

P52789 and Q2TB90, GO:0004340 and RHEA:17825, PMIDs 29298880 and
30517626. PMIDs 18350175, 30517626 and 30085091 support considering
cytosol-facing or soluble populations. Mitochondrial association
does not justify consuming matrix ATP here. Do not double-count a
soluble and an associated copy. Each site transfers one phosphate
and keeps the glucose carbon skeleton. G6P is available to GPI and
the oxidative pentose phosphate pathway. No kinase-specific pool
is added. Assume low initial G6P and permissive Mg. Buffer protons.

Mathieson et al. 2018, doi:10.1038/s41467-018-03106-1, Supplementary
Data 2, HKDC1. Primary human hepatocyte protein half-lives of
92.036 and 86.679 h give a mean of the two first-order rates
ln(2)/half-life of 0.00776398778 per hour. For this conditional comparison
assume 1 h/T and transfer the total-protein turnover to free plus
rapidly occupied HKDC1 sites. This is not an active-enzyme
measurement. Assume HK2 loss at 0.00776398778/T for comparison.

Use 0.1 U glucose for HK2 and 0.1 U for HKDC1 as illustrative
midpoints. At 1 mM/U these correspond to 0.1 and 0.1 mM. Borrow
the 0.5 U ATP comparison scale of GCK. No cellular turnover number
or ATP channeling is inferred from the localization evidence.

Each optional population counts mature active sites. No synthesis
occurs during this interval. Zero initial amounts of new stocks
indicate unspecified inputs. These rates do not establish expression
or net flux in a particular cell. All turnover choices are in 1/T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_exchange import adp_c as adp, atp_c as atp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HexoseCapture(Component):
    source = (
        "RHEA:17825. Human HK2 and HKDC1 consume one glucose and "
        "one ATP each per turnover. Independent rapid occupancy with "
        "assumed midpoints and catalytic rates."
    )
    hk2: Stock = reads_amount(U)
    hkdc1: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    g6p: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    hk2_half = parameter(0.1 * U, within=(0.001, 1000))
    hkdc1_half = parameter(0.1 * U, within=(0.001, 1000))
    atp_half = parameter(0.5 * U, within=(0.001, 1000))
    hk2_turnover = parameter(1 / T, nonnegative=True)
    hkdc1_turnover = parameter(1 / T, nonnegative=True)
    _donor = atp / (atp_half + atp)
    phosphorylate_hk2 = cycle(
        rate=hk2_turnover * hk2 * _donor * glucose / (hk2_half + glucose),
        per_cycle=[move(1, glucose, g6p), move(1, atp, adp)], publish_extent=True,
    )
    phosphorylate_hkdc1 = cycle(
        rate=hkdc1_turnover * hkdc1 * _donor * glucose / (hkdc1_half + glucose),
        per_cycle=[move(1, glucose, g6p), move(1, atp, adp)], publish_extent=True,
    )


hk2 = cell.stock(cytosol, "cytosol_facing_hk2", U)
hkdc1 = cell.stock(cytosol, "cytosol_facing_hkdc1", U)
parts: tuple[Component, ...] = (
    HexoseCapture(
        hk2=hk2, hkdc1=hkdc1, glucose=glucose, g6p=g6p, atp=atp, adp=adp,
    ),
    synthesis(hk2, 0 * U / T, source="Conditional mature input. No further supply."),
    degradation(hk2, 0.00776398778 / T, source="Assumed comparator for HKDC1 replacement."),
    synthesis(hkdc1, 0 * U / T, source="Conditional mature input. No further supply."),
    degradation(hkdc1, 0.00776398778 / T, source="Borrowed hepatocyte turnover with 1 h/T assumed."),
)
start: dict[Stock, Quantity] = {
    hk2: 0 * U,
    hkdc1: 0 * U,
}

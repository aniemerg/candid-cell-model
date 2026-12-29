"""Q14028 RHEA:29671. Human rod CNGA1/B1, PMID 34699778,
three A1 and one B1 per heterotetramer. Use cGMP activation EC50
32.2 µM at +100 mV as a proxy for gating on an inward pulse,
32.2 U under PDE9A bulk mapping of 1 µM/U. Round observed Hill
slope 1.59 to two. Do not substitute the olfactory cAMP mechanism.

Isolate the B1-containing population without modeling A1 homomers.
Compare PMCA and Na/K pump demand at equal cGMP with variable B1. Count three A1
chains and one B1 per assembled channel. Calcium moves between the
existing bath and cytosol. No claim of resolved rod microdomains.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_cyclase import cgmp
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RodCng(Component):
    source = (
        "Assume stable chain pulse and lump assembly with membrane "
        "delivery over 1 T at one chain set. Use rapid nondepleting "
        "ligand binding for sparse channels. Match GluN1 Ca permeability "
        "at saturation, omitting voltage dynamics."
    )
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    assembly = parameter((1 / 3) / (U * T), nonnegative=True)
    half = parameter(32.2 * U, within=(0.001, 1000))
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _gate = ligand * ligand / (half * half + ligand * ligand)
    deliver = cycle(rate=assembly * a * b,
                    per_cycle=[spend(3, a), spend(1, b), form(1, channel)], publish_extent=True)
    entry = flow(source=external, target=internal, rate=permeability * channel * external * _gate,
                 publish_total=True)


class RodCations(RodCng):
    source = (
        "P29973. PMID 11099344 supports mixed current in intact rods. "
        "Take a nominal 15% calcium charge fraction (Physiol Rev "
        "doi:10.1152/physrev.00008.2002) as a cross-species proxy. "
        "At 1 U Ca and 3 U Na outside, 2 * 0.1 / (2 * 0.1 + 3 * k) "
        "equals 0.15 for k = 0.378/(U T). This anchors just the initial "
        "ratio. The ions then move independently, without cotransport. "
        "Count each Na on both sides and compare pump use as A1 varies."
    )
    na_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    sodium = parameter((0.2 * 0.85 / (3 * 0.15)) / (U * T), nonnegative=True)
    admit_na = flow(source=na_out, target=na_in,
                    rate=sodium * RodCng.channel * na_out * RodCng._gate, publish_total=True)


a = cell.stock(cytosol, "available_cnga1", U)
b = cell.stock(cytosol, "available_cngb1_rod", U)
surface = cell.stock(cytosol, "rod_cnga1_b1", U)
route = RodCations(a=a, b=b, channel=surface, ligand=cgmp, external=bath, internal=calcium,
                   na_out=sodium_out, na_in=sodium_in)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {a: 0 * U, b: 0 * U, surface: 0 * U}

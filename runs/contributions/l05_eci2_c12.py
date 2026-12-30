"""MAR03355 RHEA:23719. Feed a defined C12 cohort instead of
adding it to pooled l05_eci2.cis. Keep both C12 isomers explicit
until hydration, then apply the same D-bifunctional chemistry and
ACAA1 shortening as for straight chains. Use l10_crot convention
that common ACOX1 input represents C10 here. Isomerization bypasses
one oxidase step. A full pass returns C10 plus acetyl and spends
one free CoA and NAD. Compare peroxide at varied reverse rate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l06_scpx as px
from runs.contributions.l05_catalase import acyl
from runs.contributions.l05_eci2 import CisEntry, isomerase
from runs.contributions.l08_acot4 import acaa1, acetyl
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class C12Handling(Component):
    source = (
        "O75521. Borrow 0.1/(U T) reverse from matrix C12 ECI1 as "
        "a sensitivity assumption. Use existing HSD17B4 coefficients "
        "for whole and processed sites, ACAA1 dilute 1/(U² T)."
    )
    enzyme: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    whole: Stock = reads_amount(U)
    hyd: Stock = reads_amount(U)
    dh: Stock = reads_amount(U)
    wet: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    thiolase: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    back = parameter(0.1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # HSD17B4 P51659, human apparent Km 13 uM for NAD, PMID 9089413.
    # Assume 1000 micromolar per U for nad_plus. Retain the original low-substrate slope.
    apparent_hsd17b4_nad = parameter(0.013 * U, within=(1e-8, 100000))
    reverse = flow(source=trans, target=cis, rate=back * enzyme * trans, publish_total=True)
    hydrate = flow(source=trans, target=wet, rate=px.dbp.route.hydration * (whole + hyd) * trans)
    oxidize = cycle(rate=(px.dbp.route.oxidation * (whole + dh) * wet * nad)
                 * apparent_hsd17b4_nad / (apparent_hsd17b4_nad + nad),
                    per_cycle=[spend(1, wet), spend(1, nad), form(1, keto), form(1, nadh)])
    shorten = cycle(rate=activity * thiolase * keto * coa,
                    per_cycle=[spend(1, keto), spend(1, coa), form(1, shorter), form(1, fragment)],
                    publish_extent=True)


cis, trans, wet, keto = states = tuple(
    cell.stock(px.peroxisome, name, U) for name in (
        "cis_3_dodecenoyl_coa", "trans_2_dodecenoyl_coa",
        "3r_hydroxydodecanoyl_coa", "3_oxododecanoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    CisEntry(cis=cis, enzyme=isomerase, common=trans).named("eci2_c12_entry"),
    Access(pool=trans).named("peroxisomal_trans_c12_access"),
    C12Handling(enzyme=isomerase, cis=cis, trans=trans, whole=px.dbp.active,
                hyd=px.hyd, dh=px.dh, wet=wet, keto=keto, nad=px.dbp.nad,
                nadh=px.dbp.nadh, thiolase=acaa1, coa=px.coa, shorter=acyl, fragment=acetyl),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""Last C4 decarboxylation feeds the existing lathosterol branch.

At fixed carboxysterol input vary NSDHL and compare HSD17B7 conversion
and SC5D consumption. A C28 substrate loses one carbon as CO2. One
NAD+ is reduced, then one NADPH oxidized. The ER-facing cofactors
exchange with cytosol. Ignore proton and water balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_sc5d import lathosterol
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolDemethylation(Component):
    source = (
        "Q15738, select NAD+ alternative to RHEA:34771. PMID 32140747 "
        "human NSDHL calorimetry gives Kd 151.5 micromolar for NAD+ "
        "and 21.4 for NADH, not NADP+ Km. Assume rapid competition at "
        "one site and locally map 1 U to 100 micromolar for cofactor "
        "occupancy only. Low sterol regime. Assume 1/T at unit NSDHL "
        "and full NAD+ occupancy. HSD17B7 (Mol Endocrinol 17:1715, "
        "2003) ketoreduction extended to zymostenone, followed by EBP "
        "(Q15125) delta8 to delta7 isomerization. Use 1 U/T at unit "
        "inputs for these forward steps as in l02_sc5d."
    )
    nsdhl: Stock = reads_amount(U)
    hsd: Stock = reads_amount(U)
    ebp: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    rearrangement = parameter(1 / (U * T), nonnegative=True)
    _fraction = nad / (nad + 1.515 * U + (151.5 / 21.4) * nadh)
    remove = cycle(rate=oxidation * nsdhl * acid * _fraction,
                   per_cycle=[move(1, acid, ketone), move(1, nad, nadh), form(1, co2)],
                   publish_extent=True)
    reduce = cycle(rate=reduction * hsd * ketone * nadph,
                   per_cycle=[move(1, ketone, alcohol), move(1, nadph, nadp)],
                   publish_extent=True)
    shift = cycle(rate=rearrangement * ebp * alcohol,
                  per_cycle=[move(1, alcohol, product)], publish_extent=True)


nsdhl, hsd, ebp, acid, ketone, alcohol = (
    cell.stock(cytosol, name, U) for name in (
        "er_active_nsdhl", "er_active_hsd17b7", "er_active_ebp",
        "er_4alpha_carboxy_zymostenol", "er_zymostenone", "er_zymostenol",
    )
)
route = SterolDemethylation(nsdhl=nsdhl, hsd=hsd, ebp=ebp, acid=acid, ketone=ketone,
                            alcohol=alcohol, product=lathosterol, co2=gas,
                            nad=nad, nadh=nadh, nadph=nadph, nadp=nadp)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (nsdhl, hsd, ebp) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume unit ER activity at steady delivery."),
        degradation(enzyme, 0.05 / T, source="Borrow CYP7A1 mean active lifetime of 20 T."),
    )),
)
start: dict[Stock, Quantity] = {
    nsdhl: 1 * U, hsd: 1 * U, ebp: 1 * U, acid: 0 * U, ketone: 0 * U, alcohol: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ebp = measured_lifetime("EBP", ebp)
parts = life_ebp.renew(parts)
start.update(life_ebp.start)


life_nsdhl = measured_lifetime("NSDHL", nsdhl)
parts = life_nsdhl.renew(parts)
start.update(life_nsdhl.start)

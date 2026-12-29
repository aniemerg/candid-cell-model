"""At fixed FECH output vary intracellular apo-PGRMC1 and compare
CYC1 loading and ER b5 reduction by CYB5R3. Include one heme in
loaded and each b5 redox form. Track newly added b5 above preloaded
background. No redistribution of the separate surface LDLR cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_sc5d import oxidized
from runs.contributions.l03_fech import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class B5Maturation(Component):
    source = (
        "O00264 PMID 27599036 FECH association strongest near product "
        "release and purified PGRMC1 donation to apo-cytochrome b5. "
        "Test partition of matrix product through unresolved membrane "
        "transfer at ER contacts. No direct access across intact bilayers "
        "assumed. Use one heme per PGRMC1 and one per ER b5, buffered "
        "oxidation to ferric before reduction. Match existing FECH export "
        "1/T at unit free carrier, same scale for handoff. Fixed protein "
        "cohorts over short pulse. PMID 29449567 Data 2 row 3382 "
        "hepatocyte half-lives 264.881/284.664 h do not set T."
    )
    heme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    arrival = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=arrival * carrier * heme,
                    per_cycle=[move(1, carrier, loaded), spend(1, heme)])
    donate = cycle(rate=transfer * loaded * apo,
                   per_cycle=[move(1, apo, ferric), spend(1, loaded), form(1, carrier)],
                   publish_extent=True)


carrier, loaded, apo = (cell.stock(cytosol, name, U) for name in (
    "contact_apo_pgrmc1", "contact_heme_pgrmc1", "er_apo_cyb5a"))
parts: tuple[Component, ...] = (
    B5Maturation(heme=product, carrier=carrier, loaded=loaded, apo=apo, ferric=oxidized),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, loaded, apo)}

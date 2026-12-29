"""Pigment epithelium pulse. Compare dark and lit conditions at
equal retinal input and monitor RDH11 reduction and 11-cis capture.
Count one retinal in each occupied RGR and CRALBP. Keep cis product
on the RPE side without assigning transport to a photoreceptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_hsd17b13 import retinal as trans
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rpe65 import retinal as cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinalPhotoisomerization(Component):
    source = (
        "P47804 PMID 31694912 bovine RPE photic 11-cis production, "
        "human expression and CRALBP protection. Assume ER access to "
        "cytosolic retinal and one reversible Schiff base per RGR, "
        "buffering water. Model effective photoisomerization plus "
        "hydrolysis at the 0.25/T RPE65 scale under unit illumination. "
        "Dimensionless light input, no photon or wavelength calibration. "
        "Assume 1 T encounters at unit partners and 2 T dark residence. "
        "Allow CRALBP to capture shared product for the pulse, with "
        "slower unprotected photoreversion at 0.1/T under unit light."
    )
    opsin: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    light = parameter(0, within=(0, 1))
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    reversal = parameter(0.1 / T, nonnegative=True)
    capture = cycle(rate=binding * opsin * substrate,
                    per_cycle=[move(1, opsin, loaded), spend(1, substrate)])
    detach = cycle(rate=release * loaded, per_cycle=[move(1, loaded, opsin), form(1, substrate)])
    convert = cycle(rate=light * turnover * loaded,
                    per_cycle=[move(1, loaded, opsin), form(1, product)], publish_extent=True)
    revert = cycle(rate=light * reversal * product, per_cycle=[move(1, product, substrate)])
    protect = cycle(rate=binding * product * carrier,
                    per_cycle=[move(1, carrier, held), spend(1, product)], publish_extent=True)


opsin, loaded, carrier, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "rpe_free_rgr", "rgr_all_trans_retinal", "rpe_cralbp", "cralbp_11_cis_retinal",
    )
)
parts: tuple[Component, ...] = (
    RetinalPhotoisomerization(opsin=opsin, substrate=trans, loaded=loaded, product=cis,
                             carrier=carrier, held=held),
    Access(pool=opsin).named("rpe_rgr_access"),
    Access(pool=loaded).named("rgr_retinal_access"),
    Access(pool=cis).named("rpe_cis_retinal_access"),
    synthesis(opsin, 0 * U / T, source="Optional ER RGR supply. Fixed CRALBP pulse."),
    degradation(opsin, 0.1 / T, source="Borrow free RPE65 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

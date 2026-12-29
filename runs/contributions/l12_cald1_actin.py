"""PMID 2947901, reconstituted vascular smooth muscle thin filaments.
Transfer only the dense 1:7 caldesmon:actin occupancy limit to a
conditional tropomyosin-permissive ACTB stress fiber. Exclude sparse
1:28 sites. Reuse the plain CALD1 and calcium-loaded CaM forms.
Compare PAK3 access and actin turnover with and without polymer.
Count seven polymer subunits and one CALD1 per patch and additionally
one CaM and four calcium per ternary. Release returns polymer intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cald1 import CaldesmonContact, plain, repaired, calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Patch(Component):
    source = (
        "Assume one available patch per seven mobile polymer units, "
        "1/(U T) collision and 2 T residence. Only plain CALD1 "
        "enters. Assume CaM leaves ternary before patch dissociation."
    )
    actin: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    capture = parameter((1 / 7) / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * actin * protein,
                 per_cycle=[spend(7, actin), move(1, protein, complex_)], publish_extent=True)
    release = cycle(rate=escape * complex_,
                    per_cycle=[form(7, actin), move(1, complex_, protein)])


patch = cell.stock(cytosol, "cald1_seven_actb", U)
ternary = cell.stock(cytosol, "cald1_seven_actb_cam_ca4", U)
parts: tuple[Component, ...] = (
    Patch(actin=filament, protein=plain, complex_=patch).named("cald1_actin_patch"),
    Access(pool=patch).named("cald1_patch_access"),
    CaldesmonContact(client=patch, cam=repaired, ca=calcium, bound=ternary).named("actin_cald1_cam"),
)
start: dict[Stock, Quantity] = {patch: 0 * U, ternary: 0 * U}

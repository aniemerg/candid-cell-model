"""Optional membrane-adjacent muscle Z-disc cohort. PMID 25433700,
human alpha-actinin-2 structure and titin binding measurements. PIP2
favors the open state that binds titin Z-repeat 7. Count one available
end per preformed dimer, with the opposite end unresolved. Zr7 is
distinct from the CAPN3 sites in l01_titin_capn3. Restrict exchange
with surface PIP2 to the fraction within reach of the sarcolemma.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TitinAnchor(Component):
    source = (
        "Limiting ordered pathway. Neglect basal opening and assume "
        "one PIP2 retained per accessible ACTN2 end until Zr7 detaches. "
        "Borrow 1 T unit-input binding and 2 T release from cortical "
        "tethers, doubling residence for the titin contact as an estimate."
    )
    dimer: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    open_end: Stock = reads_amount(U)
    repeat: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(open_end, capacity=limit * open_end, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    detach = parameter(0.25 / T, nonnegative=True)
    open_site = cycle(rate=binding * dimer * lipid,
                      per_cycle=[move(1, dimer, open_end), spend(1, lipid)])
    close = cycle(rate=release * open_end,
                  per_cycle=[move(1, open_end, dimer), form(1, lipid)])
    bind = cycle(rate=binding * open_end * repeat,
                 per_cycle=[move(1, open_end, anchored), spend(1, repeat)], publish_extent=True)
    unbind = cycle(rate=detach * anchored,
                   per_cycle=[move(1, anchored, open_end), form(1, repeat)])


dimer, opened, repeat, anchored = (
    cell.stock(cytosol, name, U) for name in (
        "peripheral_actn2_dimer", "actn2_pip2", "peripheral_titin_zr7", "actn2_pip2_zr7",
    )
)
parts: tuple[Component, ...] = (
    TitinAnchor(dimer=dimer, lipid=pip2, open_end=opened, repeat=repeat, anchored=anchored),
)
# Vary Zr7 at matched ACTN2 and follow PLC substrate availability.
# Open and anchored each hold one PIP2 and one dimer, anchored adds one Zr7.
start: dict[Stock, Quantity] = {s: 0 * U for s in (dimer, opened, repeat, anchored)}

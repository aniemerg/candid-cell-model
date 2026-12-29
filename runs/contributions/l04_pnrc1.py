"""PMID 30373810. Human cell data link PNRC1 to nucleolar
recruitment of DCP1A/DCP2 and decreased capped U8. Model an
optional shuttling PNRC1 cohort. Assume reversible relocation
of one active enzyme and one adaptor per PNRC1 and an effective
cap loss on released U8. No purified DCP2 substrate specificity
or exact cap chemistry inferred. Keep a separate cap equivalent.
Uncapped U8 retains its NOP58 allotment but cannot reload here.

Compare U8 available to DDX51-dependent maturation and DCP1A
available for ALDH2 at matched U8 supply. Count the nucleolar
complex in all three factor inventories. Cytosolic owners
supply and retire the free decapping proteins.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_pnrc2 import dcp1a
from runs.contributions.l04_dcp2 import dcp2
from runs.contributions.l06_ddx51 import u8
from runs.nuclear_inventory import cell, nucleus


class NucleolarDecapping(Component):
    source = "Assume unit-input relocation in 1 T, 2 T residence and DCP2 scale 1/(U T), water buffered."
    carrier: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    relocate = cycle(rate=loading * carrier * adaptor * enzyme,
                     per_cycle=[move(1, carrier, recruited), spend(1, adaptor), spend(1, enzyme)])
    recycle = cycle(rate=release * recruited,
                    per_cycle=[move(1, recruited, carrier), form(1, adaptor), form(1, enzyme)])
    remove = cycle(rate=activity * recruited * guide,
                   per_cycle=[move(1, guide, body), form(1, cap)], publish_extent=True)


carrier, recruited, body, cap = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "mobile_pnrc1", "nucleolar_pnrc1_dcp1a_dcp2", "uncapped_u8_nop58", "released_u8_cap",
    )
)
parts: tuple[Component, ...] = (
    NucleolarDecapping(carrier=carrier, adaptor=dcp1a, enzyme=dcp2, recruited=recruited,
                       guide=u8, body=body, cap=cap),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

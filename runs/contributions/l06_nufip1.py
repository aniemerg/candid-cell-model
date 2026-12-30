"""UPB-O00567-Q9UHK0. PMID 19620283 and 25404746 support a
RUVBL-bridged assembly intermediate and NUFIP release. Resolve
a branch with preloaded SNU13:NUFIP1 before RNA capture. Replace
part of l06_nol11.precursor by a U3 pulse lacking SNU13. Vary
NUFIP1 sets at matched NOP58 and compare NOP56 use and U8 access.
Each completed U3 retains SNU13, NOP58, NOP56 and FBL. Release
NUFIP1 to the soluble pool without supplying another SNU13.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_nol11 import active, nop56, nop58, u3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class NufipAssembly(Component):
    source = (
        "Order based on PMID 25404746. Buffer nuclear RUVBL1/2 "
        "and other factors. Assume one effective ATP hydrolysis per "
        "remodeling as for NOPCHAP1, rapid nuclear nucleotide exchange "
        "and 1 T per step at unit inputs. No direct NOP56 binding "
        "or measured turnover inferred. Closed assembly pulse."
    )
    carrier: Stock = reads_amount(U)
    snu: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * carrier * snu,
                 per_cycle=[move(1, carrier, early), spend(1, snu)])
    recruit = cycle(rate=association * early * partner,
                    per_cycle=[move(1, early, module), spend(1, partner)])
    load = cycle(rate=assembly * module * rna * enzyme,
                 per_cycle=[move(1, module, loaded), spend(1, rna), spend(1, enzyme)])
    remodel = cycle(rate=assembly * loaded * late * atp,
                    per_cycle=[move(1, loaded, mature), spend(1, late), form(1, carrier),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


carrier, snu, early, module, rna, loaded = (
    cell.stock(nucleus, name, U) for name in (
        "free_nufip1", "free_snu13", "nufip1_snu13", "nufip1_snu13_nop58",
        "u3_before_snu13", "nufip1_u3_before_nop56",
    )
)
parts: tuple[Component, ...] = (
    NufipAssembly(carrier=carrier, snu=snu, early=early, partner=nop58, module=module,
                  rna=rna, enzyme=active, loaded=loaded, late=nop56, mature=u3,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, snu, early, module, rna, loaded)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l06_nufip1_carrier_access"),
)

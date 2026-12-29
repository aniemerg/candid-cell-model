"""R-HSA-9933238, PMID 30343899. Alternate BRM module on canonical BAF.

Select SS18, ACTL6A, ACTB and BCL7A with SMARCA2 from the existing
ncBAF assembly route. Either DPF2-bearing ARID scaffold can capture
one such module or the SMARCA4 alternative. Use identical effective
opening rates to isolate allocation effects from motor selectivity.

Compare SS18 supply at fixed SMARCA2 and SMARCA4. Binding withholds
one module from the BICRA branch and one scaffold from SMARCA4 until
dissociation. Count each completed complex toward both totals.
Hepatocyte total SMARCA2 (17200 copies/cell, PMID 35579278) exceeds
the maximal 6450 SMARCC1 homodimer cores in that reference. Neither
total fixes functional nuclear module availability.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_cbaf_dpf import decorated
from runs.contributions.l07_cbaf_motor import CanonicalOpening, ModuleDocking
from runs.contributions.l07_ncbaf_brm import motor, atp_c, adp_c, phosphate_c
from runs.nuclear_inventory import cell, nucleus


active = {}
start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = ()
for variant in ("a", "b"):
    name = "cbaf_brm_dpf2_arid1" + variant
    assembled = cell.stock(nucleus, name, U)
    active[variant] = assembled
    start[assembled] = 0 * U
    parts += (
        ModuleDocking(scaffold=decorated[variant, 2], partner=motor, assembled=assembled).named(name + "_dock"),
        CanonicalOpening(enzyme=assembled, closed=ac.closed, opened=ac.opened, atp=atp_c,
                         adp=adp_c, phosphate=phosphate_c).named(name + "_open"),
    )

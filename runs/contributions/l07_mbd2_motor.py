"""Q9UBB5. PMC4381075 supports MBD2 contact with methylated DNA,
NuRD HDAC core and p66alpha (GATAD2A) recruitment of CHD4. Transfer
the single CHD4 and CDK2AP1 unit assumption from l07_chd4_nurd
(PMC8246863). Select untagged GATAD2A without MBD3L accessory.
Use a maintained dyad as representative of a competent methylated
region. Assume docking permits occlusion in the pooled accessible
fraction. No assignment of that effect to a specific promoter.

At matched MBD2 compare maintained CpG availability. The bound state
withholds one dyad from TET2, one motor from MBD3 and one core from
PWWP2A. Both motor states retain K9/K27 hydrolysis. Only docked
CHD4 uses four ATP per closure with matched ADP and phosphate,
as in l07_chd4_step. Preserve existing free component turnover.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_chd4_nurd as motor
from runs.contributions.l07_dnmt1 import full
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class MethylDock(NucleosomeContact):
    source = "Assume 1/(U T) capture and 2 T residence as for MBD3L1-containing MBD2."


assembled = cell.stock(nucleus, "chd4_cdk2ap1_mbd2_gatad2a_nurd", U)
localized = cell.stock(nucleus, "chd4_mbd2_maintained_cpg", U)
parts: tuple[Component, ...] = (
    motor.Chd4Assembly(available=motor.bridged["mbd2_a"], mbd=motor.chd4,
                       gatad=motor.partner, bound=assembled).named("mbd2_chd4_assembly"),
    RemodelerAccess(pool=assembled).named("mbd2_chd4_access"),
    MethylDock(reader=assembled, free=full, bound=localized),
    motor.hydrolysis(assembled),
    motor.hydrolysis(localized),
    motor.Chd4Closure(enzyme=localized, accessible=ac.opened, occluded=ac.closed,
                      atp=motor.atp_c, adp=motor.adp_c, pi=motor.phosphate_c).named("mbd2_chd4_closure"),
)
start: dict[Stock, Quantity] = {assembled: 0 * U, localized: 0 * U}

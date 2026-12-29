"""SIRT1 activation of the shared RORA-dependent BMAL1 promoter.

R-HSA-9961791 and R-HSA-9960046. Chang and Guarente, Cell 2013
S0092867413005941, support promoter association and positive output
in a mouse clock context. Supply an optional fully acetylated PGC-1α
plus NRIP1 cohort compatible with l07_arntl. NRIP1 is a passenger
assumption. Exclude l10_pgc1a's distinct muscle 2P single-site route.
Use the free RORA pool shared with SREBF1. Each promoter-bound set
excludes alternate binding on the same response element.

Compare equal acetylated sets and RORA with low and high available
NAD. SIRT1 retention diverts it from H4 and clock resetting. Completion
returns SIRT1 and yields the normal p300-competent promoter, supporting
BMAL1 translation. Acetylated sets plus completed sets count each PGC
once. Gross full conversions debit thirteen NAD and generate thirteen
nicotinamide and acetyl-ADP-ribose equivalents each.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, l07_sirt1 as s
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebf1 import rora
from runs.nuclear_inventory import cell, nucleus


class AcetylatedRORE(Component):
    source = (
        "R-HSA-9961791. Lump capture of one RORA and one cofactor set "
        "on the l07_arntl timescale at unit inputs. No binding order inferred."
    )
    receptor: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * receptor * acetyl * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, receptor), spend(1, acetyl), spend(1, vacant), form(1, bound)],
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, receptor), form(1, acetyl), form(1, vacant)],
    )


class SirtCapture(NucleosomeContact):
    source = "R-HSA-9961791. Assume one SIRT1 with 2 T reversible residence before conversion."


class PgcReset(Component):
    source = (
        "R-HSA-9960046. Coarse full conversion of the selected 13-acetyl "
        "form. Divide H4-like throughput at 1 U bound enzyme by thirteen "
        "for sequential work. Assume equivalent sites and linear NAD "
        "dependence. Partial forms, water and protons implicit."
    )
    enzyme_bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nam: Stock = reads_amount(U)
    acetyl_adpr: Stock = reads_amount(U)
    throughput = parameter(0.5 / (U * T), nonnegative=True)
    reset = cycle(
        rate=throughput * enzyme_bound * nad / 13,
        per_cycle=[
            spend(1, enzyme_bound), spend(13, nad), form(1, free), form(1, active),
            form(13, nam), form(13, acetyl_adpr),
        ],
        publish_extent=True,
    )


acetyl = cell.stock(nucleus, "ac13_ppargc1a_nrip1_sets", U)
bound = cell.stock(nucleus, "arntl_rore_ac13", U)
held = cell.stock(nucleus, "arntl_rore_ac13_sirt1", U)
start: dict[Stock, Quantity] = {acetyl: 0 * U, bound: 0 * U, held: 0 * U}
loading = AcetylatedRORE(
    receptor=rora, acetyl=acetyl, vacant=bm.vacant, bound=bound, opened=ac.opened, closed=ac.closed,
)
capture = SirtCapture(reader=s.sirt1, free=bound, bound=held)
erase = PgcReset(
    enzyme_bound=held, active=bm.bound, free=s.sirt1, nad=s.nad, nam=s.nicotinamide,
    acetyl_adpr=s.acetyl_adpr,
)
parts: tuple[Component, ...] = (
    loading, capture, erase,
    RemodelerAccess(pool=bm.vacant).named("arntl_rore_access"),
    RemodelerAccess(pool=bound).named("arntl_ac13_access"),
    RemodelerAccess(pool=held).named("arntl_sirt_access"),
)

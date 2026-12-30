"""Live HeLa state as SC03 inventory keys.

Only one balance exists per independent amount. Some stock *readouts*
are composites or differences. In particular, never add the historical
His+Asn aggregates to the individual tRNA stocks. A snapshot is not a
start dictionary for the full catalogue. Its kinetics replace the catalog
rates locally and its scale is specific to this HeLa projection.
"""

from cellmodel import U
from runs.contributions import (
    l03_ctlh_pkm as m2,
    l03_ldha as ld,
    l03_rars2 as matrix,
    l05_dtd1 as cyt,
    l06_qng1 as ng,
    l08_glut1 as gl,
    l10_agl as hk,
    l10_exchange as nt,
    l10_pkm as m1,
)
from runs.nuclear_inventory import cell as inventory
from runs.expression_inventory import cytosol
from . import native as n
from .cell import POS, _snapshot
from .expression import I

q = n.q

# Only new molecular forms. Total protein estimates and active fractions
# are not distinct translation products.
nucleoside = inventory.stock(cytosol, "queuosine", U)
hk2 = inventory.stock(cytosol, "active_hk2", U)
pfkp = inventory.stock(cytosol, "pfkp_subunits", U)
# HeLa, isoform-resolved AQUA peptides, Table 1
# https://pmc.ncbi.nlm.nih.gov/articles/PMC3248187/ . The measured split
# constrains expression. Assign one competent site per isoform chain
# as an upper bound. Kinetics absorb occupancy and tetramer abundance.
# Keep a single owner of the combined protein synthesis and loss.
PKM2_FRACTION = 0.984


def amounts(cell, state):
    """Return amounts on the exact Stock objects imported by SC03 users."""
    phase, _, energy, z = _snapshot(state)
    template, busy, protein = phase
    b, c = cell.program, cell.context
    scale = c.copies_per_u
    fmol = 1000.0 / c.cytosol_pl
    pmol = 1.0 / c.pmol_per_well(1.0, state[POS["population"]] * cell.well.initial_cells)
    totals = protein * cell.protein_u
    tgt = state[POS["tgt_u"]]
    a4 = state[POS["ldha_a4_u"]]
    cellular = {
        q.queuine: z[2],
        nucleoside: z[3],
        ng.qmp: z[4],
        ng.active: totals[I["QNG1"]],
        # Count products before any metabolic reuse. Growth redistributes
        # a fixed cumulative well amount over a changing number of cells.
        q.guanine: z[17] * pmol,
        ng.r5p: z[18] * pmol,
        q.tgt: tgt,
        q.qtrt1: totals[I["QTRT1"]] * c.accessible_tgt - tgt,
        q.qtrt2: totals[I["QTRT2"]] * c.accessible_tgt - tgt,
        n.slc35f2: state[POS["surface_slc35f2_u"]],
        n.ACTIVE[0]: totals[I["QTMAN"]],
        n.ACTIVE[1]: totals[I["QTGAL"]],
        q.ready: state[POS["adjusted_ready_u"]],
        q.engaged: 0.5 - state[POS["adjusted_ready_u"]],
        nt.atp_c: energy.cyt_atp * fmol,
        nt.adp_c: energy.cyt_adp * fmol,
        cyt.amp: energy.cyt_amp * fmol,
        nt.atp_m: energy.matrix_atp * fmol,
        nt.adp_m: energy.matrix_adp * fmol,
        matrix.amp: energy.matrix_amp * fmol,
        ld.pyruvate: energy.pyruvate * fmol,
        gl.glucose: energy.free_glucose * fmol,
        gl.carrier: state[POS["surface_glut1_u"]],
        hk.hk1: totals[I["HK1"]],
        hk2: totals[I["HK2"]],
        pfkp: totals[I["PFKP"]],
        m2.active: PKM2_FRACTION * totals[I["PKM"]],
        m1.active: (1.0 - PKM2_FRACTION) * totals[I["PKM"]],
        ld.message: template[I["LDHA"]] * b.templates[I["LDHA"]] / scale,
        ld.engaged: busy[I["LDHA"]] * b.occupied[I["LDHA"]] / scale,
        ld.tr.free: b.capacity_now(protein, busy)[1] / scale,
        ld.chains: cell.a4_eligible * totals[I["LDHA"]] - 4 * a4,
        ld.active: a4,
    }
    for i in range(4):
        cellular[n.G[i]] = cell.pools[i] - z[5 + i] - (z[7 + i] if i >= 2 else 0.0)
        cellular[n.MOD[i]] = z[5 + i] - (z[9 + i] if i >= 2 else 0.0)
        if i >= 2:
            j = i - 2
            cellular[n.PROTECTED[j]] = z[9 + j]
            cellular[n.SUGAR[j]] = z[11 + j]
            cellular[n.DONOR[j]] = z[13 + j]
            cellular[n.SPENT[j]] = z[27 + j]
    cellular[q.g34] = cellular[n.his_g] + cellular[n.asn_g]
    cellular[q.q34] = cellular[n.his_q] + cellular[n.asn_q]
    return {stock: float(amount) * U for stock, amount in cellular.items()}

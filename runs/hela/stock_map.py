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
    l06_ldh4 as mixed_ldh,
    l03_mct4 as mct4,
    l10_mct1 as mct1,
    l10_acly as acly,
    l03_mdh2 as mdh2,
    l10_got1 as got1,
    l03_got2 as got2,
    l03_slc25a11 as ogc,
    l03_slc25a12 as agc1,
    l03_slc25a13 as agc2,
    l10_fbp2 as sugar,
    l10_glycogen as glycogen,
    l10_pygl as pygl,
    l10_gapdh as gap,
    l10_phgdh as serine,
    l10_pyruvate as pyruvate,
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
from .cell import POS, BIO, LOWER, _snapshot
from .metabolism import I, complexes

q = n.q

# Only new molecular forms. Total protein estimates and active fractions
# are not distinct translation products.
nucleoside = inventory.stock(cytosol, "queuosine", U)
hk2 = inventory.stock(cytosol, "active_hk2", U)
pfkp = inventory.stock(cytosol, "pfkp_subunits", U)
ldhb4 = inventory.stock(cytosol, "active_ldh_b4", U)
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
    if cell.met is not None:
        v = state[BIO]
        params = cell.met.p
        # Whole-cell extracts (Choe et al. Data S1) approximate the split
        # of the rapidly interconverting upstream hexose phosphate pool.
        g6_share = 0.0814857 / (0.0814857 + 0.0715606)
        _, mixed, b4 = complexes(totals[I["LDHA"]], totals[I["LDHB"]], a4, cell.a4_eligible)
        _, _, carrier1, carrier4 = cell.met.mct(0.0, 0.0, 0.0, 0.0, totals * scale)
        cellular.update(
            {
                hk.g6p: g6_share * v[0] * fmol,
                sugar.f6p: (1.0 - g6_share) * v[0] * fmol,
                sugar.fbp: energy.phosphorylated_glucose * fmol,
                glycogen.glycogen: v[1] * fmol,
                glycogen.complex_gys1: min(totals[I["GYS1"]], totals[I["GYG1"]]),
                pygl.active: totals[I["PYGL"]],
                mixed_ldh.active: mixed,
                ldhb4: b4,
                ld.lactate: v[2] * fmol,
                ld.nadh: v[3] * fmol / params.redox_buffer,
                ld.nad: (cell.met.total_nad - v[3]) * fmol / params.redox_buffer,
                gap.gapdh: totals[I["GAPDH"]],
                gap.pgk1: totals[I["PGK1"]],
                mct1.active: carrier1 / scale,
                mct4.active: carrier4 / scale,
                mct4.message: template[I["SLC16A3"]] * b.templates[I["SLC16A3"]] / scale,
                mct4.engaged: busy[I["SLC16A3"]] * b.occupied[I["SLC16A3"]] / scale,
                acly.mdh1: totals[I["MDH1"]],
                mdh2.active: totals[I["MDH2"]],
                got1.active: totals[I["GOT1"]],
                got2.active: totals[I["GOT2"]],
                ogc.active: totals[I["SLC25A11"]],
                agc1.active: totals[I["SLC25A12"]],
                agc2.active: totals[I["SLC25A13"]],
            }
        )
    if cell.met is not None and cell.met.path is not None:
        pools = cell.met.path.speciate(energy, state[LOWER])
        cellular.update(
            {
                sugar.fbp: pools.fbp * fmol,
                sugar.gap: pools.gap * fmol,
                sugar.dhap: pools.dhap * fmol,
                gap.bpg: pools.bpg * fmol,
                gap.pg3: pools.pg3 * fmol,
                serine.pg2: pools.pg2 * fmol,
                pyruvate.pep: pools.pep * fmol,
            }
        )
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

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
from runs.nuclear_inventory import cell as inventory, nucleus
from runs.expression_inventory import cytosol, matrix as matrix_compartment
from . import native as n
from .cell import POS, BIO, LOWER, FUEL
from .metabolism import I, complexes
from . import fuel
from .qtrt_rna import GENES as QTRT_GENES

q = n.q

# Only new molecular forms. Total protein estimates and active fractions
# are not distinct translation products.
nucleoside = inventory.stock(cytosol, "queuosine", U)
# Same precursor key as Boundless f714613a2, expression_sources.supply.
# It is a subset of QTRT1 chains and has no separate protein mass.
immature_qtrt1 = inventory.stock(cytosol, "qtrt1_expression_new_chain", U)
# Suffixes in Boundless f714613a2, transcript_production.locus. Each
# quantity is an amount on the HeLa reference scale, even in the nucleus.
TRANSIT_SUFFIX = {
    "paused": "paused_pol_ii",
    "elongating": "elongating_pol_ii",
    "precursor": "precursor_rna",
    "u2_bound": "u2_precursor",
    "mature": "mature_rna",
    "export_bound": "export_bound_rna",
}
hk2 = inventory.stock(cytosol, "active_hk2", U)
pfkp = inventory.stock(cytosol, "pfkp_subunits", U)
ldhb4 = inventory.stock(cytosol, "active_ldh_b4", U)
# HeLa, isoform-resolved AQUA peptides, Table 1
# https://pmc.ncbi.nlm.nih.gov/articles/PMC3248187/ . The measured split
# constrains expression. Assign one competent site per isoform chain
# as an upper bound. Kinetics absorb occupancy and tetramer abundance.
# Keep a single owner of the combined protein synthesis and loss.
PKM2_FRACTION = 0.984


def amounts(cell, state, *, time=0., inputs=None):
    """Return amounts on the exact Stock objects imported by SC03 users."""
    phase, _, energy, z = cell.snapshot(state)
    template, busy, protein = phase
    b, c = cell.program, cell.context
    scale = c.copies_per_u
    fmol = 1000.0 / c.cytosol_pl
    pmol = 1.0 / c.pmol_per_well(1.0, state[POS["population"]] * cell.well.initial_cells)
    totals = protein * cell.protein_u
    link = cell.coupling
    if link is not None:
        totals = link.competent(state, totals)
    combined = link is not None and link.has_signal
    nad_change = link.nad_adjust(state) if combined else 0.
    tgt = state[POS["tgt_u"]]
    first, second = cell.qtrt_chains(totals, tgt, cell.immature_qtrt1(state))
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
        q.qtrt1: first.raw_free_u,
        q.qtrt2: second.raw_free_u,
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
    if cell.immature_index is not None:
        cellular[immature_qtrt1] = first.immature_u
    stages = cell.transit_stocks(state)
    if stages is not None or cell.immature_index is not None:
        for j, gene in enumerate(QTRT_GENES):
            prefix = gene.lower() + "_expression_"
            i = I[gene]
            cellular[inventory.stock(cytosol, prefix + "mrna", U)] = (
                template[i] * b.templates[i] / scale
            )
            cellular[inventory.stock(cytosol, prefix + "ribosomes", U)] = (
                busy[i] * b.occupied[i] / scale
            )
            if stages is not None:
                for name, value in zip(cell.config.qtrt_rna.stages, stages[j], strict=True):
                    key = prefix + TRANSIT_SUFFIX[name]
                    cellular[inventory.stock(nucleus, key, U)] = value / scale
    if cell.met is not None:
        v = state[BIO]
        params = cell.met.p
        # Whole-cell extracts (Choe et al. Data S1) approximate the split
        # of the rapidly interconverting upstream hexose phosphate pool.
        g6_share = 0.0814857 / (0.0814857 + 0.0715606)
        _, mixed, b4 = complexes(totals[I["LDHA"]], totals[I["LDHB"]], a4, cell.a4_eligible)
        transport = totals * scale
        if combined:
            transport[I["BSG"]] *= 1 - link.ca.p.bsg_pmca_fraction
        _, _, carrier1, carrier4 = cell.met.mct(0.0, 0.0, 0.0, 0.0, transport)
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
                ld.nad: (cell.met.total_nad + nad_change - v[3]) * fmol / params.redox_buffer,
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
    if cell.fuel is not None:
        from runs.contributions import (
            l03_gls as gls,
            l10_glud1 as glud,
            l05_snat1 as sn1,
            l06_snat2 as sn2,
            l08_asct2 as asc,
            l10_ak1 as ak,
            l10_respiration as resp,
            l08_vglut1 as ves,
        )

        # Do not silently identify KGA-specific stocks with total GLS.
        # ANT2 has a flux in l10_exchange but no carrier stock there.
        form = cell.fuel.p.capacity
        active_gls = (
            gls.active
            if form == "kga"
            else inventory.stock(
                matrix_compartment, "gls_total_sites" if form == "extract" else "gls_gac_sites", U
            )
        )
        ant = inventory.stock(matrix_compartment, "inserted_ant2", U)
        share_m = cell.fuel.vol_m / cell.fuel.vol
        qn, gn = state[FUEL][:2] * fmol
        fi = fuel.I
        cellular.update(
            {
                sn1.glutamine: qn * (1.0 - share_m),
                gls.glutamine: qn * share_m,
                ves.glutamate: gn * (1.0 - share_m),
                gls.glutamate: gn * share_m,
                active_gls: totals[fi["GLS"]],
                glud.active: totals[fi["GLUD1"]],
                ak.active: totals[fi["AK1"]],
                ant: totals[fi["SLC25A5"]],
                resp.active_v: totals[fi["ATP5F1A"]] / 3.0,
                sn1.snat1: totals[fi["SLC38A1"]],
                sn2.active: totals[fi["SLC38A2"]],
                asc.surface: totals[fi["SLC1A5"]] / 3.0,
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
    if combined:
        from runs import nucleotide_pools as bases
        from runs.contributions import (
            l01_rab15 as rab, l01_tfr2 as receptor, l03_gale as gale,
            l06_nars1 as nars, l10_asns as asns, l12_lztfl1_tfrc as tether,
            l10_nak as ions,
            l11_steap3 as reduction,
        )
        from . import galactose, guanylate, purine_entry, transferrin

        # Report remaining shared substrates after all clients, including
        # reuse of Q-liberated products. Gross release and spending are
        # separate cumulative quantities in the trajectory table.
        guan = state[link.purines]
        entry = state[link.entry]
        iron = state[link.iron]
        sugars = state[link.sugar]
        aa = state[link.aa]
        roles = cell.rhs(time, state, inputs if inputs is not None else cell.controls(), expose=True)
        observed = roles.unified
        cellular.update({
            ions.sodium_in: state[link.alkali][0] * fmol,
            ions.potassium_in: state[link.alkali][1] * fmol,
            ions.sodium_out: state[link.alkali][2] * pmol,
            ions.potassium_out: state[link.alkali][3] * pmol,
            reduction.enzyme: observed["tf_steap3_endosomal_u"],
            reduction.transporter: observed["tf_dmt1_endosomal_u"],
            reduction.ferric: observed["tf_ferric_u"] / 2,
            reduction.ferrous: observed["tf_ferrous_u"] / 2,
            q.guanine: entry[purine_entry.INDEX["guanine_fmol"]] * fmol,
            ng.r5p: entry[purine_entry.INDEX["ribose_5p_fmol"]] * fmol,
            n.SPENT[0]: guan[guanylate.INDEX["gdp_fmol"]] * fmol,
            n.SPENT[1]: sugars[galactose.INDEX["cyt_udp_u"]],
            bases.gtp: guan[guanylate.INDEX["gtp_fmol"]] * fmol,
            bases.ppi: guan[guanylate.INDEX["ppi_fmol"]] * fmol,
            bases.utp: state[link.uridine][1] * fmol,
            bases.ctp: state[link.pyrimidine][4] * fmol,
            gale.udp_glucose: sugars[galactose.INDEX["cyt_udp_glc_u"]],
            gale.enzyme: totals[cell.indices["GALE"]],
            asns.active: totals[cell.indices["ASNS"]],
            asns.asp: aa[0] * fmol, asns.asn: aa[1] * fmol,
            nars.active: totals[cell.indices["NARS1"]],
            nars.free: (link.amino.total[1] - aa[3]) * fmol, nars.charged: aa[3] * fmol,
            receptor.holo: iron[transferrin.INDEX["holo_pmol"]] * pmol,
            receptor.apo: iron[transferrin.INDEX["apo_pmol"]] * pmol,
            receptor.tfrc: observed["tf_tfrc_free_u"],
            receptor.bound1: iron[transferrin.INDEX["bound_u"]],
            receptor.returning1: iron[transferrin.INDEX["sorting_u"]],
            rab.waiting: iron[transferrin.INDEX["waiting_u"]],
            tether.loaded: iron[transferrin.INDEX["adaptor_loaded_u"]],
            ld.tr.free: roles.expression.free / scale,
        })
        if "resp_v_active_u" in observed:
            cellular[resp.active_v] = observed["resp_v_active_u"]
            cellular[resp.active_iii] = observed["resp_iii_active_u"]
    return {stock: float(amount) * U for stock, amount in cellular.items()}

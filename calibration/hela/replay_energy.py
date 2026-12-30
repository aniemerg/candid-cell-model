"""Energetic, growth and reserve challenges in the same cell."""

from dataclasses import replace
from runs.hela.cell import Cell, CellConfig, Condition, s, en
from runs.hela import fuel, shared
from .ledger import one, subset
from .replay import point


def matrix(run, tag):
    src = "data/adenylates/depaoli_fig2e"
    run.source(src, "integrated/withdrawal")
    cfg = CellConfig()
    if tag == "shared":
        cfg = shared.configure(cfg)
    if tag == "uncoupled_HK":
        cfg = replace(cfg, matrix_hk=0.0)
    if tag == "previous":
        cfg = replace(cfg, metabolism=None, energy=en.EnergyParameters())
    if tag == "no_glycogen":
        cfg = replace(
            cfg, metabolism=replace(cfg.metabolism, initial_glycogen_pg=0.0, fed_glycogen_pg=0.0)
        )
    obs = subset(src)
    t = [float(r["time_after_switch_s"]) for r in obs]
    v = (
        Cell(cfg)
        .integrate([x / 3600.0 for x in t], Condition(glucose_mM=0.0), rtol=run.rtol)
        .rows()
    )
    run.balance("Withdrawal", v)
    prev = {
        float(r["second"]): r["predicted_atp"]
        for r in subset("integrated/withdrawal", model="previous")
    }
    z = [
        point("Matrix", x, f"{x:g} s", r["mito_atp_ratio"], p["matrix_sensor"], prev[x], use=x > 0)
        for x, r, p in zip(t, obs, v, strict=True)
    ]
    run.measure(
        "atp_matrix",
        z,
        axis="Seconds after glucose removal",
        plot="line",
        caption="Serial fluorescence samples from a representative trace, normalized at the switch. Peak timing and amplitude are separate constraints.",
    )


def acute(run, tag):
    from . import adaptation_grid as grid, fuel_response, acute_release

    run.source("data/acute_fuel/summary", "adaptation_grid/acute_points")
    initial = CellConfig(well=s.Exposure())
    cfg = (
        shared.configure(initial)
        if tag == "shared"
        else grid.options(fuel.responsive(initial))[tag]
    )
    z = fuel_response.simulate(Cell(cfg), tag, 2.0, 0.0, rtol=run.rtol)
    run.balance("One-hour ATP", z)
    obs = acute_release.released()["ATP"]
    result = []
    for r in z:
        g, cp = r["glucose_mM"], r["cp_uM"]
        old = one(
            "adaptation_grid/acute_points",
            scenario="original",
            assay="ATP",
            glucose_mM=f"{g:g}",
            cp_uM=f"{cp:g}",
        )
        y = obs[g, cp]
        result.append(
            point(
                "Inhibitor" if cp else "Vehicle",
                g,
                f"{g:g} mM",
                y["mean"],
                r["ATP_nmol_mg"],
                old["predicted"],
                width=y["sample_SD"],
            )
        )
    run.measure(
        "adaptive_acute",
        sorted(result, key=lambda x: x.x),
        plot="line",
        axis="Initial glucose (mM)",
        uncertainty="Sample SD",
        caption="Separate 1 h endpoints, ordered by glucose concentration. Inhibitor modeled as loss of phosphorylase activity.",
    )


def day(run, tag):
    from . import adaptation_grid as grid, hant_release

    run.source("data/hant/fig3", "adaptation_grid/hant")
    setup = fuel.responsive(
        CellConfig(
            well=s.Exposure(initial_cells=50000.0, medium_ml=2.0),
            finite_glucose=True,
            finite_organic_acids=True,
        )
    )
    cfg = shared.configure(setup) if tag == "shared" else grid.options(setup)[tag]
    by = {}
    for g in (25.0, 0.0):
        rows = grid.response(tag, cfg, g, rtol=run.rtol)
        run.balance(f"{g:g} mM · ATP", rows)
        for r in rows:
            if r["hours"] == 24.5:
                by[r["medium"], r["remaining"]] = r["ATP_nmol_mg"]
    prev = {
        (r["medium"], float(r["remaining"])): float(r["ATP_nmol_mg"])
        for r in subset("adaptation_grid/hant", scenario="original", hours="24.5")
    }
    _, _, obs = hant_release.released()
    z = []
    for m in ("CTRL", "GLN"):
        for name, chemical in zip(hant_release.TREAT, ("vehicle", "1 µM", "2.5 µM"), strict=True):
            if m == "CTRL" and name == "DMSO":
                continue
            u = float(name == "DMSO")
            y = obs[m, name] / obs["CTRL", "DMSO"]
            z.append(
                point(
                    "24 h",
                    len(z),
                    ("Fed" if m == "CTRL" else "Gln") + " · " + chemical,
                    y,
                    by[m, u] / by["CTRL", 1.0],
                    prev[m, u] / prev["CTRL", 1.0],
                )
            )
    run.measure(
        "adaptive_day",
        z,
        caption="Relative to fed vehicle. Both oligomycin doses assume full inhibition. The same prediction is scored against both separate measurements.",
    )


def pgk(run, tag):
    from . import pgk_transfer as pg

    files = [
        "data/pgk_transfer/relative_rates",
        "data/pgk_transfer/fig11_selected_points",
        "pgk_transfer/points",
    ]
    run.source(*files)
    cache = {}
    by = {}
    for panel, level, g, q, n in pg.conditions():
        model = tag if tag != "primary" else ("joint" if panel == "12" else "revised")
        cfg = shared.configure(pg.options(n)["joint"]) if tag == "shared" else pg.options(n)[model]
        for condition, f in ((pg.NC, 1.0), (pg.KD, pg.RESIDUAL)):
            key = (model, g, q, n, f)
            if key not in cache:
                cache[key] = pg.simulate(cfg, g, q, f, rtol=run.rtol)
                run.balance(
                    f"{model} · {g:g} mM · {q:g} mM Gln · {n:g} cells · {condition}", cache[key]
                )
            by[panel, level, condition] = cache[key]
    z = []
    for r in subset(files[0], condition=pg.KD):
        panel = r["figure"][:2]
        level = float(r["level"])
        a = r["analyte"].split("_")[0]
        prev = one(
            files[2],
            scenario="lumped",
            metric="rate_ratio",
            panel=panel,
            level=f"{level:g}",
            analyte=a,
        )
        p, b = [pg.slope(by[panel, level, c], a) for c in (pg.KD, pg.NC)]
        desc = {"11": "glucose (mM)", "12": "glutamine (mM)", "13": "density (10⁴ cells)"}[panel]
        name = f"{a.capitalize()} rate · vary {desc}"
        z.append(
            point(
                name,
                level,
                f"{level:g}",
                r["relative_rate"],
                p / b,
                prev["predicted"],
                width=r["pixel_halfwidth"],
            )
        )
    run.measure(
        "pgk_transfer",
        z,
        plot="line",
        axis="Medium or seeding level",
        unit="rate ratio",
        uncertainty="Reading range",
        caption="Least-squares slope at 1–6 h after perturbation divided by control. A value of one is no response.",
    )
    z = []
    for r in subset(files[1]):
        g = r["analyte"].split("_")[0]
        t, c = int(r["time_h"]), r["condition"]
        old = one(
            files[2], scenario="lumped", metric="umol_million", hours=t, condition=c, analyte=g
        )
        z.append(
            point(
                g.capitalize() + " · " + ("control" if c == pg.NC else "PGK reduced"),
                t,
                f"{t} h",
                r["cumulative"],
                by["11", 8.0, c][t][g],
                old["predicted"],
                width=r["pixel_halfwidth"],
            )
        )
    run.measure(
        "pgk_transfer_abs",
        sorted(z, key=lambda x: x.x),
        plot="line",
        axis="Hours",
        uncertainty="Reading range",
        caption="The 8 mM experiment alone has separated markers for both groups at these times.",
    )

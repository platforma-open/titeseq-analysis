import type { PlRef } from "@platforma-sdk/model";
import { describe, expect, it } from "vitest";
import { runErrors } from "./run-errors.testutil";
import type {
  BlockArgs,
  BlockData,
  BlockDataV1,
  BlockDataV3,
  BlockDataV5,
  BlockDataV6,
  BlockDataV9,
} from "./index";
import { kind } from "@platforma-open/platforma-open.titeseq-analysis.kind";
import {
  HILL_GATE_INDEX_DEFAULTS,
  dataModel,
  deriveArgs,
  initBlockData,
  migrateV1ToV2,
  migrateV2ToV3,
  migrateV3ToV4,
  migrateV4ToV5,
  migrateV5ToV6,
  migrateV6ToV7,
  migrateV8ToV9,
  SECTIONS,
} from "./index";

const ref = (name: string): PlRef => ({ __isRef: true, blockId: "b1", name });

/** The chart states v10 drops, with values off any default so a copy cannot pass for a keep. */
const LEGACY_GRAPHS = {
  graphStateTitrationCurves: {
    title: "Titration Curves",
    template: "dots",
    currentTab: null,
    layersSettings: { dots: {} },
    axesSettings: { axisX: { scale: "log" } },
  },
  graphStateKDHistogram: {
    title: "Kd,app Distribution",
    template: "bins",
    currentTab: null,
    layersSettings: { bins: {} },
    axesSettings: { axisX: { scale: "log" }, other: { binsCount: 30 } },
  },
} as Pick<BlockDataV9, "graphStateTitrationCurves" | "graphStateKDHistogram">;

/**
 * A project stored by the block as published — v2.4.0's `BlockData`, which had no equation to
 * name. The settings are deliberately off their defaults: a migration that quietly reseeds them
 * would pass against a project that happened to sit at every default.
 */
const v240Project: BlockDataV1 = {
  abundanceRef: ref("abundance"),
  filterRef: ref("filter"),
  concentrationColumnRef: ref("concentration"),
  binColumnRef: ref("bin"),
  antigenColumnRef: ref("antigen"),
  sortFractionColumnRef: ref("sortFraction"),
  targetAntigen: "CD19",
  minReadsPerConcentration: 7,
  minConcentrationPoints: 8,
  r2ThresholdGood: 0.9,
  r2ThresholdFailed: 0.3,
  nMin: 0.75,
  nMax: 3,
  hookEffectThresholdBin: 0.35,
  hookEffectThresholdNoBin: 0.05,
  hookEffectMinReads: 50,
  defaultBlockLabel: "CD19 - Abundance",
  customBlockLabel: "CD19 titration",
  tableState: initBlockData().tableState,
  ...LEGACY_GRAPHS,
  graphStateAffinityVsFit: initBlockData().graphStateAffinityVsFit,
  settingsOpen: true,
};

/** The project as the block will hold it after the upgrade, through the real version chain. */
const upgraded = (): BlockData => {
  const migrated = dataModel.migrate({ version: "v1", data: v240Project });
  expect(migrated.version).toBe("v10");
  return migrated.data;
};

/** The args the model projects from a given state — what the staleness gate compares. */
const argsOf = (data: BlockData): BlockArgs => deriveArgs(data);
describe("a project created on v2.4.0 or earlier", () => {
  it("is pinned to the equation it ran, by name", () => {
    const data = upgraded();
    // Not `toBe` alone: an absent field would read `undefined`, and `undefined` defaults forward
    // to the new equation the moment anything reads it.
    expect(Object.hasOwn(data, "equation")).toBe(true);
    expect(data.equation).toBe("hill_gate_index");
  });

  it("does not pick up the equation a new block gets", () => {
    expect(initBlockData().equation).toBe("log_fluorescence");
    expect(upgraded().equation).not.toBe(initBlockData().equation);
  });

  it("keeps every setting, reference and piece of view state it stored", () => {
    const data = upgraded();
    const {
      defaultBlockLabel: _,
      graphStateTitrationCurves: _t,
      graphStateKDHistogram: _k,
      ...stored
    } = v240Project;
    for (const [field, value] of Object.entries(stored)) {
      expect(data[field as keyof BlockData]).toEqual(value);
    }
  });

  it("projects the args v2.4.0 projected, so the upgrade does not stale it", () => {
    // v2.4.0's args lambda is not in the tree, but its output is reconstructible: the v2 data
    // model adds `equation` and `plateauFloor` to args and nothing else, so the bytes must match.
    const args = argsOf(upgraded());
    expect(Object.hasOwn(args, "equation")).toBe(false);
    expect(Object.hasOwn(args, "plateauFloor")).toBe(false);
  });

  it("carries a plateau floor its equation never reads", () => {
    expect(upgraded().plateauFloor).toBe(0.667);
  });

  it("arrives with no R² limit, and its args name none", () => {
    expect(upgraded().r2GateMin).toBeUndefined();
    expect(Object.hasOwn(upgraded(), "r2GateEnabled")).toBe(false);
    expect(Object.hasOwn(argsOf(upgraded()), "r2GateMin")).toBe(false);
  });
});

describe("a project created on a v2 development build", () => {
  const v2Project = migrateV1ToV2(v240Project);

  it("arrives with no R² limit, so it rates its fits as it did", () => {
    const migrated = dataModel.migrate({
      version: "v2",
      data: { ...v2Project, equation: "log_fluorescence" },
    });
    expect(migrated.version).toBe("v10");
    expect(migrated.data.r2GateMin).toBeUndefined();
  });

  it("moves nothing else", () => {
    const { r2GateEnabled: _e, r2GateMin: _m, ...rest } = migrateV2ToV3(v2Project);
    expect(rest).toEqual(v2Project);
  });
});

describe("a block created on the v2 data model", () => {
  it("fits the log-fluorescence equation", () => {
    expect(initBlockData().equation).toBe("log_fluorescence");
    expect(initBlockData().plateauFloor).toBe(0.667);
  });

  it("sends its equation and floor by name, so nothing has to be inferred", () => {
    const args = argsOf({
      ...initBlockData(),
      abundanceRef: ref("abundance"),
      concentrationColumnRef: ref("concentration"),
      // The default equation fits gate fluorescence, so a new block needs gates.
      binColumnRef: ref("bin"),
    });
    expect(args).toMatchObject({ equation: "log_fluorescence", plateauFloor: 0.667 });
  });

  it("cannot run the default equation on frequency-only data", () => {
    // No-bin mode survives only on v2.4.0's equation. Run stays disabled with a reason
    // rather than the job failing in Python after submission.
    expect(
      runErrors({
        ...initBlockData(),
        abundanceRef: ref("abundance"),
        concentrationColumnRef: ref("concentration"),
        binColumnRef: undefined,
      }),
    ).toContain("requires a FACS bin column");
  });

  it("runs v2.4.0's equation on frequency-only data, as it always did", () => {
    expect(
      runErrors({
        ...initBlockData(),
        equation: "hill_gate_index",
        abundanceRef: ref("abundance"),
        concentrationColumnRef: ref("concentration"),
        binColumnRef: undefined,
      }),
    ).toBe("");
  });
});

describe("the args carry only the settings the selected equation reads", () => {
  const configured: BlockData = {
    ...initBlockData(),
    abundanceRef: ref("abundance"),
    concentrationColumnRef: ref("concentration"),
    binColumnRef: ref("bin"),
    binFluorescenceColumnRef: ref("binFluorescence"),
  };

  it("log fluorescence omits every hill_gate_index setting", () => {
    const args = argsOf(configured);
    for (const field of Object.keys(HILL_GATE_INDEX_DEFAULTS)) {
      expect(Object.hasOwn(args, field), field).toBe(false);
    }
    expect(args).toMatchObject({ binFluorescenceColumnRef: ref("binFluorescence") });
  });

  it("log fluorescence runs with an invalid hill_gate_index setting the drawer hides", () => {
    expect(runErrors({ ...configured, nMin: 3, nMax: 2 })).toBe("");
  });

  it("a hidden hill_gate_index setting does not change log fluorescence args", () => {
    expect(argsOf({ ...configured, r2ThresholdGood: 0.95 })).toEqual(argsOf(configured));
  });

  it("hill_gate_index omits the plateau floor, the R² gate and gate fluorescence", () => {
    const args = argsOf({ ...configured, equation: "hill_gate_index", r2GateMin: 0.8 });
    for (const field of ["plateauFloor", "r2GateMin", "binFluorescenceColumnRef"]) {
      expect(Object.hasOwn(args, field), field).toBe(false);
    }
  });
});

describe("the R² and SE limits", () => {
  const configured: BlockData = {
    ...initBlockData(),
    abundanceRef: ref("abundance"),
    concentrationColumnRef: ref("concentration"),
    binColumnRef: ref("bin"),
  };

  it("start a new block at Minimum R² 0.8 and Maximum Kd,app SE 1", () => {
    expect(argsOf(configured)).toMatchObject({ r2GateMin: 0.8, kdSeGateMax: 1 });
  });

  it("send no R² limit when it is cleared", () => {
    expect(Object.hasOwn(argsOf({ ...configured, r2GateMin: undefined }), "r2GateMin")).toBe(false);
  });

  it("send each limit that is set, on its own", () => {
    expect(argsOf({ ...configured, r2GateMin: 0.6 })).toMatchObject({ r2GateMin: 0.6 });
    const seOnly = argsOf({ ...configured, r2GateMin: undefined, kdSeGateMax: 1 });
    expect(seOnly).toMatchObject({ kdSeGateMax: 1 });
    expect(Object.hasOwn(seOnly, "r2GateMin")).toBe(false);
  });

  it("disable Run on a limit out of range", () => {
    expect(runErrors({ ...configured, r2GateMin: 1.2 })).toContain("between 0 and 1");
    expect(runErrors({ ...configured, r2GateMin: -0.1 })).toContain("between 0 and 1");
    expect(runErrors({ ...configured, kdSeGateMax: 0 })).toContain(
      "Maximum Kd,app SE must be above 0",
    );
  });

  it("never sends the complete-titration rule, which is withheld", () => {
    for (const requireAllConcentrations of [undefined, false, true]) {
      const args = argsOf({ ...configured, requireAllConcentrations });
      expect(Object.hasOwn(args, "requireAllConcentrations")).toBe(false);
    }
  });
});

describe("a project stored on the v7 data model", () => {
  const { ntTableState: _n, ...v7Project }: BlockData = {
    ...initBlockData(),
    abundanceRef: ref("abundance"),
    concentrationColumnRef: ref("concentration"),
    binColumnRef: ref("bin"),
    customBlockLabel: "CD19 titration",
    settingsOpen: true,
  };
  // A v7 project 2.5.2 wrote with a current error-model name.
  const stored = { ...v7Project, ...LEGACY_GRAPHS };
  const migrated = () => dataModel.migrate({ version: "v7", data: stored });

  it("drops the stored replicate settings", () => {
    const tuned = dataModel.migrate({
      version: "v7",
      data: {
        ...stored,
        replicateErrorModel: "phillips",
        replicateFitErrorCutoff: 1,
        replicateR2Floor: 0.8,
        replicateCensoredMajority: 0.9,
      },
    });
    for (const key of [
      "replicateErrorModel",
      "replicateFitErrorCutoff",
      "replicateR2Floor",
      "replicateCensoredMajority",
    ])
      expect(Object.hasOwn(tuned.data, key)).toBe(false);
  });

  it("creates a block from a 2.5.x template that carries replicate settings, and ignores them", () => {
    const params = kind.parseInitializationParams({
      replicateErrorModel: "phillips",
      replicateFitErrorCutoff: 1,
      replicateR2Floor: 0.8,
      replicateCensoredMajority: 0.9,
    });
    expect(initBlockData(params)).toEqual(initBlockData());
  });

  it("gains an empty nucleotide variant table state", () => {
    expect(migrated().version).toBe("v10");
    expect(migrated().data.ntTableState).toEqual(initBlockData().ntTableState);
  });

  it("keeps everything it stored", () => {
    const { ntTableState: _added, ...rest } = migrated().data;
    expect(rest).toEqual(v7Project);
  });

  it("projects the args it projected", () => {
    expect(JSON.stringify(argsOf(migrated().data))).toBe(
      JSON.stringify(argsOf({ ...v7Project, ntTableState: initBlockData().ntTableState })),
    );
  });
});

describe("the pages", () => {
  const GRAPHS = ["/affinity-vs-fit"];

  it("are the main table, the graph page, then the run-quality page", () => {
    expect(SECTIONS.map((s) => s.href)).toEqual(["/", ...GRAPHS, "/run-quality"]);
  });
});

describe("the migration function on its own", () => {
  it("writes the equation into the data, not only into the args", () => {
    expect(migrateV1ToV2(v240Project).equation).toBe("hill_gate_index");
  });

  it("is a no-op for everything else", () => {
    const { equation: _e, plateauFloor: _p, ...rest } = migrateV1ToV2(v240Project);
    expect(rest).toEqual(v240Project);
  });
});

describe("a project stored on the v3 data model", () => {
  const stored: BlockDataV3 = migrateV2ToV3(migrateV1ToV2(v240Project));
  const migrated = () => dataModel.migrate({ version: "v3", data: stored });

  it("gains unset replicates and the per-replicate view state", () => {
    expect(migrated().version).toBe("v10");
    expect(migrated().data.replicateColumnRef).toBeUndefined();
    expect(migrated().data.replicateTableState).toEqual(initBlockData().replicateTableState);
  });

  it("ends without the per-replicate chart state v4 added", () => {
    expect(migrateV3ToV4(stored)).toHaveProperty("graphStateReplicates");
    expect(migrated().data).not.toHaveProperty("graphStateReplicates");
  });

  it("moves nothing else", () => {
    const {
      replicateErrorModel: _m,
      replicateCensoredMajority: _c,
      replicateTableState: _t,
      graphStateReplicates: _g,
      ...rest
    } = migrateV3ToV4(stored);
    expect(rest).toEqual(stored);
  });

  it("projects not one byte of replicate argument", () => {
    const args = argsOf(migrated().data);
    expect(Object.keys(args).filter((k) => k.startsWith("replicate"))).toEqual([]);
  });
});

describe("a project stored on the v4 data model", () => {
  const stored = (minConcentrationPoints: number | undefined): BlockDataV5 => ({
    ...migrateV3ToV4(migrateV2ToV3(migrateV1ToV2(v240Project))),
    minConcentrationPoints,
  });
  const migrated = (n: number | undefined) => dataModel.migrate({ version: "v4", data: stored(n) });

  it.each([3, 4])("raises a point count of %i to 5", (n) => {
    expect(migrated(n).version).toBe("v10");
    expect(migrated(n).data.minConcentrationPoints).toBe(5);
  });

  it.each([5, 8])("keeps a point count of %i", (n) => {
    expect(migrated(n).data.minConcentrationPoints).toBe(n);
  });

  it("keeps a cleared point count cleared", () => {
    expect(migrated(undefined).data.minConcentrationPoints).toBeUndefined();
  });

  it("moves nothing else", () => {
    const { minConcentrationPoints: _n, ...rest } = migrateV4ToV5(stored(3));
    const { minConcentrationPoints: _o, ...before } = stored(3);
    expect(rest).toEqual(before);
  });
});

describe("the sample replicates", () => {
  const configured: BlockData = {
    ...initBlockData(),
    abundanceRef: ref("abundance"),
    concentrationColumnRef: ref("concentration"),
    binColumnRef: ref("bin"),
  };
  const equations = ["log_fluorescence", "hill_gate_index"] as const;
  const replicateKeys = (data: BlockData) =>
    Object.keys(argsOf(data)).filter((k) => k.startsWith("replicate"));

  it.each(equations)("%s sends no replicate byte without a column", (equation) => {
    expect(replicateKeys({ ...configured, equation })).toEqual([]);
  });

  it("the column is the only replicate byte", () => {
    expect(replicateKeys({ ...configured, replicateColumnRef: ref("replicate") })).toEqual([
      "replicateColumnRef",
    ]);
  });

  it("is unset on a new block and on an upgraded project", () => {
    expect(initBlockData().replicateColumnRef).toBeUndefined();
    expect(upgraded().replicateColumnRef).toBeUndefined();
    expect(replicateKeys(upgraded())).toEqual([]);
  });
});

describe("a project stored on the v5 data model", () => {
  const base = (): BlockDataV5 => ({
    ...migrateV4ToV5(migrateV3ToV4(migrateV2ToV3(migrateV1ToV2(v240Project)))),
    equation: "log_fluorescence",
    r2GateMin: 0.85,
    kdSeGateMax: 1.5,
  });
  const migrated = (r2GateEnabled: boolean) =>
    dataModel.migrate({ version: "v5", data: { ...base(), r2GateEnabled } });
  it("with the checkbox off, clears both limits", () => {
    expect(migrated(false).version).toBe("v10");
    expect(migrated(false).data.r2GateMin).toBeUndefined();
    expect(migrated(false).data.kdSeGateMax).toBeUndefined();
  });

  it("with the checkbox on, keeps both limits", () => {
    expect(migrated(true).data).toMatchObject({ r2GateMin: 0.85, kdSeGateMax: 1.5 });
  });

  it("projects the args it projected, so it does not re-run", () => {
    // v5 sent both limits with the checkbox on, and neither with it off.
    const off = argsOf(migrated(false).data);
    expect(Object.hasOwn(off, "r2GateMin")).toBe(false);
    expect(Object.hasOwn(off, "kdSeGateMax")).toBe(false);
    expect(argsOf(migrated(true).data)).toEqual({ ...off, r2GateMin: 0.85, kdSeGateMax: 1.5 });
  });

  it("drops the checkbox and moves nothing else", () => {
    const { r2GateEnabled: _e, ...rest } = base();
    const data = migrateV5ToV6({ ...base(), r2GateEnabled: true });
    expect(Object.hasOwn(data, "r2GateEnabled")).toBe(false);
    expect(data).toEqual(rest);
  });
});

describe("a project stored on the v6 data model", () => {
  const stored = (): BlockDataV6 =>
    migrateV5ToV6({
      ...migrateV4ToV5(migrateV3ToV4(migrateV2ToV3(migrateV1ToV2(v240Project)))),
      r2GateEnabled: false,
    });

  it("drops the pool-derived label and starts the subtitle's input part empty", () => {
    const data = migrateV6ToV7(stored());
    expect(Object.hasOwn(data, "defaultBlockLabel")).toBe(false);
    expect(data.subtitleLabel).toBe("");
  });

  it("moves nothing else", () => {
    const { defaultBlockLabel: _, ...rest } = stored();
    const { subtitleLabel: _s, ...data } = migrateV6ToV7(stored());
    expect(data).toEqual(rest);
  });
});

describe("a project stored on the v8 data model", () => {
  const oldSource = (name: string) =>
    `{"kind":"column","name":"{\\"name\\":\\"${name}\\",\\"resolvePath\\":[\\"main\\",\\"summaryPf\\"]}","type":"Double"}`;
  const withChart = (equation: BlockData["equation"]): BlockDataV9 => {
    const data = { ...initBlockData(), ...LEGACY_GRAPHS };
    const graph = structuredClone(data.graphStateAffinityVsFit);
    graph.title = "mine";
    graph.optionsState!.components.x = {
      type: "simple",
      selectorStates: [{ selectedSource: oldSource("kdPlotPosition") }],
    };
    return { ...data, equation, graphStateAffinityVsFit: graph };
  };

  it("starts a chart drawn on a plot position over, on the scale of its equation", () => {
    const lf = migrateV8ToV9(withChart("log_fluorescence")).graphStateAffinityVsFit;
    const hill = migrateV8ToV9(withChart("hill_gate_index")).graphStateAffinityVsFit;
    expect(JSON.stringify(lf)).not.toContain("PlotPosition");
    expect(lf.title).toBe("");
    expect(lf.axesSettings?.axisY?.scale).toBe("log");
    expect(hill.axesSettings?.axisY?.scale).toBe("linear");
  });

  it("keeps any other chart and moves nothing else", () => {
    const data = { ...initBlockData(), ...LEGACY_GRAPHS };
    expect(migrateV8ToV9(data)).toEqual(data);
    const { graphStateAffinityVsFit: _g, ...rest } = withChart("log_fluorescence");
    const { graphStateAffinityVsFit: _m, ...migrated } = migrateV8ToV9(
      withChart("log_fluorescence"),
    );
    expect(migrated).toEqual(rest);
  });
});

describe("a project stored on the v9 data model", () => {
  const stored: BlockDataV9 = {
    ...initBlockData(),
    ...LEGACY_GRAPHS,
    abundanceRef: ref("abundance"),
    concentrationColumnRef: ref("concentration"),
    binColumnRef: ref("bin"),
    customBlockLabel: "CD19 titration",
    graphStateAffinityVsFit: { ...initBlockData().graphStateAffinityVsFit, title: "mine" },
    settingsOpen: true,
  };
  const migrated = () => dataModel.migrate({ version: "v9", data: stored });

  it("drops the titration-curves and Kd histogram chart states", () => {
    expect(migrated().version).toBe("v10");
    expect(Object.hasOwn(migrated().data, "graphStateTitrationCurves")).toBe(false);
    expect(Object.hasOwn(migrated().data, "graphStateKDHistogram")).toBe(false);
  });

  it("keeps every other field", () => {
    const { graphStateTitrationCurves: _t, graphStateKDHistogram: _k, ...rest } = stored;
    expect(migrated().data).toEqual(rest);
  });

  it("projects the args it projected, so it does not re-run", () => {
    expect(JSON.stringify(argsOf(migrated().data))).toBe(JSON.stringify(argsOf(stored)));
  });

  it("is absent from a new block", () => {
    expect(Object.hasOwn(initBlockData(), "graphStateTitrationCurves")).toBe(false);
    expect(Object.hasOwn(initBlockData(), "graphStateKDHistogram")).toBe(false);
  });
});

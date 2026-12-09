import { REPLICATE_AXIS } from "@platforma-open/platforma-open.titeseq-analysis.model";
import { getRawPlatformaInstance, isLabelColumn, pTableValue } from "@platforma-sdk/model";
import type { PTableColumnSpec, PTableHandle } from "@platforma-sdk/model";

/** Index of the variant axis in a drill-down table's specs: the axis other than the replicate. */
export function variantAxisIndex(specs: PTableColumnSpec[]): number {
  return specs.findIndex((s) => s.type === "axis" && s.spec.name !== REPLICATE_AXIS);
}

/**
 * The first row's value in a drill-down table's label column, when the table holds `variantKey`.
 * A drill-down table holds one variant, so row 0 names it. Undefined when the table is empty, has
 * no label column, or still holds the previous selection's variant. The model cannot resolve the
 * label: the clonotype axis value is an opaque key, and its label column is Parquet-partitioned.
 */
export async function readTableLabel(
  handle: PTableHandle,
  variantKey: string,
): Promise<string | undefined> {
  const driver = getRawPlatformaInstance().pFrameDriver;
  const specs = await driver.getSpec(handle);
  const iLabel = specs.findIndex((s) => s.type === "column" && isLabelColumn(s.spec));
  const iVariant = variantAxisIndex(specs);
  if (iLabel < 0 || iVariant < 0) return undefined;
  const { rows } = await driver.getShape(handle);
  if (rows === 0) return undefined;
  const [variants, labels] = await driver.getData(handle, [iVariant, iLabel], {
    offset: 0,
    length: 1,
  });
  if (String(pTableValue(variants, 0)) !== variantKey) return undefined;
  const label = pTableValue(labels, 0);
  return typeof label === "string" ? label : undefined;
}

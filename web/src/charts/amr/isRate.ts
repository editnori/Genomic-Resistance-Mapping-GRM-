/** Only finite shares can be positioned on a rate chart. Zero is measured. */
export const isRate = (value: number | null | undefined): value is number =>
  typeof value === "number" && Number.isFinite(value) && value >= 0 && value <= 1;

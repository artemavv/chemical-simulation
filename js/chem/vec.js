/** Tiny 3-vector helpers on [x, y, z] arrays (DOM/Three-free). */
export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const scale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const length = a => Math.hypot(a[0], a[1], a[2]);
export const distance = (a, b) => length(sub(a, b));

/** Unit vector, or null if the input is (nearly) zero. */
export function normalize(a) {
  const l = length(a);
  return l > 1e-9 ? scale(a, 1 / l) : null;
}

/** Component of `a` perpendicular to unit vector `u`, normalized; null if `a` is (nearly) parallel to `u`. */
export function perpendicularPart(a, u) {
  const p = sub(a, scale(u, dot(a, u)));
  return length(p) > 1e-6 ? normalize(p) : null;
}

/** Some unit vector perpendicular to unit vector `u` (prefers world-up, deterministic). */
export function anyPerpendicular(u) {
  return perpendicularPart([0, 1, 0], u) ?? perpendicularPart([1, 0, 0], u);
}

/** Angle between two vectors, degrees. */
export function angleDeg(a, b) {
  const c = dot(a, b) / (length(a) * length(b));
  return (Math.acos(Math.max(-1, Math.min(1, c))) * 180) / Math.PI;
}

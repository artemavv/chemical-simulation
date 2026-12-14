/** Registry of bond demos. Each demo is a plain config object; the engine is shared. */
const demos = new Map();

export function registerDemo(demo) {
  demos.set(demo.id, demo);
}

export function getDemo(id) {
  const demo = demos.get(id);
  if (!demo) throw new Error(`Unknown demo: ${id}`);
  return demo;
}

export function listDemos() {
  return [...demos.values()];
}

/**
 * Web Worker: runs the salt-in-water simulation.
 * In:  { type: 'load', run, salt, halfExtents, temperature }, { type: 'temperature', temperature },
 *      { type: 'frame', fs } — compute that much more and send one keyframe
 * Out: { run, waterCount, time, sites } — sites as in sim/saltWater.js; the first one after 'load' is the start
 */
import { getSalt } from '../data/salts.js';
import { SaltWaterSimulation } from '../sim/saltWater.js';

let sim = null, run = 0;

function send() {
  const sites = Float32Array.from(sim.sites);
  self.postMessage({ run, waterCount: sim.waterCount, time: sim.time, sites }, [sites.buffer]);
}

self.onmessage = ({ data }) => {
  if (data.type === 'load') {
    run = data.run;
    sim = new SaltWaterSimulation(getSalt(data.salt), data.halfExtents);
    sim.temperature = data.temperature;
    sim.settle();
    send();
  } else if (data.type === 'temperature') {
    if (sim) sim.temperature = data.temperature;
  } else if (data.type === 'frame') {
    sim.advance(data.fs);
    send();
  }
};

import { test } from 'node:test';
import assert from 'node:assert/strict';
import { ELEMENTS, getElement } from '../js/data/elements.js';
import { sigmaPiDemo } from '../js/demos/sigmaPi.js';

test('element data is consistent', () => {
  for (const [key, el] of Object.entries(ELEMENTS)) {
    assert.equal(key, el.symbol);
    assert.ok(el.covalentRadius > 0);
    assert.match(el.color, /^#[0-9a-f]{6}$/);
    assert.ok(el.valence <= el.valenceElectrons);
    // Octet rule (duet for H): typical valence = electrons needed to fill the shell.
    const shellCapacity = el.valenceShell === 1 ? 2 : 8;
    assert.equal(el.valence, Math.min(el.valenceElectrons, shellCapacity - el.valenceElectrons), el.symbol);
    assert.equal(el.electronegativity == null, el.valence === 0, el.symbol);
  }
});

test('every demo element exists', () => {
  for (const s of sigmaPiDemo.elements) assert.ok(getElement(s));
  assert.throws(() => getElement('Xx'));
});

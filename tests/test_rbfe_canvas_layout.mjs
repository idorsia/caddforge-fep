import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';

const source = await readFile(new URL('../src/cadd_fep/gui_static/rbfe-canvas-layout.js', import.meta.url));
const { arrangeCards, cardLink, cardSize, cardsOverlap } = await import('data:text/javascript;base64,' + source.toString('base64'));

const node = (ligand_id, layout_x, layout_y) => ({ ligand_id, layout_x, layout_y });
const link = (source_id, target_id) => ({ source_id, target_id });

test('old tightly packed drafts get enough space between cards for clickable links', () => {
  const network = { nodes: [node('a', 0, 0), node('b', 10, 0)], edges: [link('a', 'b')] };
  arrangeCards(network);

  const [a, b] = network.nodes;
  assert.equal(cardsOverlap(a, b), false);
  const segment = cardLink(a, b);
  assert.ok(segment.x1 > a.layout_x + cardSize.width / 2);
  assert.ok(segment.x2 < b.layout_x - cardSize.width / 2);
  assert.ok(segment.x2 - segment.x1 > 50);
});

test('adding ligands preserves a spaced-out saved layout', () => {
  const a = node('a', -80, 100);
  const b = node('b', 240, 570);
  const c = node('c');
  arrangeCards({ nodes: [a, b, c], edges: [link('b', 'c')] });

  assert.deepEqual([a.layout_x, a.layout_y, b.layout_x, b.layout_y], [-80, 100, 240, 570]);
  assert.equal(cardsOverlap(b, c), false);
});

test('large graphs fit into nonoverlapping positions', () => {
  const nodes = Array.from({length: 500}, (_, i) => node(String(i)));
  const edges = nodes.slice(1).map((item, i) => link(nodes[i].ligand_id, item.ligand_id));
  arrangeCards({ nodes, edges });

  assert.ok(nodes.every(item => Number.isFinite(item.layout_x) && Number.isFinite(item.layout_y)));
  assert.ok(nodes.every((item, i) => nodes.slice(i + 1).every(other => !cardsOverlap(item, other))));
});

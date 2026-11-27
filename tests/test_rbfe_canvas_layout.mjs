import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';

const source = await readFile(new URL('../src/cadd_fep/gui_static/rbfe-canvas-layout.js', import.meta.url));
const { arrangeCards, cardLink, cardSize, cardsOverlap, nearestOpenPosition } = await import('data:text/javascript;base64,' + source.toString('base64'));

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
  assert.equal(c.layout_y, b.layout_y);
});

test('manual drops keep close placements and never move another card', () => {
  const neighbor = node('b', 0, 0);
  const close = node('a', cardSize.width + 12, 0);
  assert.equal(nearestOpenPosition(close, [neighbor]), close);
  const drop = nearestOpenPosition(node('a', 0, 15), [neighbor]);
  assert.equal(cardsOverlap(drop, neighbor, 10), false);
  const a = { ...close, ...drop, ligand_id: 'a' };
  arrangeCards({ nodes: [a, neighbor], edges: [link('a', 'b')] });
  assert.deepEqual(a, { ...close, ...drop, ligand_id: 'a' });
  assert.deepEqual(neighbor, node('b', 0, 0));
});

test('connected layout reduces link lengths compared with the compact grid', () => {
  const leaves = Array.from({length: 8}, (_, i) => String(i));
  const edges = leaves.map(id => link('hub', id));
  const nodes = [node('hub'), ...leaves.map(id => node(id))];
  const cost = mode => {
    const copy = nodes.map(item => ({ ...item }));
    arrangeCards({nodes: copy, edges}, {mode});
    const [hub, ...rest] = copy;
    return rest.reduce((sum, item) => sum + Math.hypot(item.layout_x - hub.layout_x, item.layout_y - hub.layout_y), 0);
  };
  assert.ok(cost('connected') < cost('grid'));
  assert.equal(cost('connected'), cost('connected'));
});

test('large graphs fit into nonoverlapping positions', () => {
  const nodes = Array.from({length: 500}, (_, i) => node(String(i)));
  const edges = nodes.slice(1).map((item, i) => link(nodes[i].ligand_id, item.ligand_id));
  arrangeCards({ nodes, edges });

  assert.ok(nodes.every(item => Number.isFinite(item.layout_x) && Number.isFinite(item.layout_y)));
  assert.ok(nodes.every((item, i) => nodes.slice(i + 1).every(other => !cardsOverlap(item, other))));
});

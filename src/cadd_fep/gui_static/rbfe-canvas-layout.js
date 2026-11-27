/** Display geometry for the shared workbench network canvas. */
export const cardSize = { width: 168, height: 122 };
const step = { x: cardSize.width + 108, y: cardSize.height + 90 };
const clearance = 54;

const placed = node => Number.isFinite(node.layout_x) && Number.isFinite(node.layout_y);

export function cardsOverlap(a, b) {
  return Math.abs(a.layout_x - b.layout_x) < cardSize.width + clearance
    && Math.abs(a.layout_y - b.layout_y) < cardSize.height + clearance;
}

function connectedGroups(nodes, edges) {
  const byId = new Map(nodes.map(node => [node.ligand_id, node]));
  const neighbors = new Map(nodes.map(node => [node.ligand_id, new Set()]));
  for (const { source_id, target_id } of edges) {
    if (byId.has(source_id) && byId.has(target_id)) {
      neighbors.get(source_id).add(target_id);
      neighbors.get(target_id).add(source_id);
    }
  }
  const order = (a, b) => neighbors.get(b).size - neighbors.get(a).size || a.localeCompare(b);
  const seen = new Set();
  const groups = [];
  for (const id of [...byId.keys()].sort(order)) {
    if (seen.has(id)) continue;
    const queue = [id];
    seen.add(id);
    for (const member of queue) {
      for (const neighbor of [...neighbors.get(member)].sort(order)) {
        if (seen.has(neighbor)) continue;
        seen.add(neighbor);
        queue.push(neighbor);
      }
    }
    groups.push(queue.map(member => byId.get(member)));
  }
  return groups.sort((a, b) => b.length - a.length);
}

export function moveCard(node, x, y) {
  node.layout_x = x;
  node.layout_y = y;
  node.properties = { ...node.properties, layout_x: x, layout_y: y };
}

export function arrangeCards(network, { reset = false } = {}) {
  if (!network?.nodes.length) return;
  const existing = network.nodes.filter(placed);
  const crowded = existing.some((node, index) => existing.slice(index + 1).some(other => cardsOverlap(node, other)));
  const retain = !reset && !crowded;
  const pending = retain ? network.nodes.filter(node => !placed(node)) : network.nodes;
  if (!pending.length) return;
  const groups = connectedGroups(pending, network.edges);
  const width = Math.ceil(Math.sqrt(pending.length * 1.5));
  const nextRow = Array(width).fill(0);
  const top = retain && existing.length ? Math.max(...existing.map(node => node.layout_y)) + step.y : step.y / 2;

  for (const group of groups) {
    const columns = Math.ceil(Math.sqrt(group.length));
    const rows = Math.ceil(group.length / columns);
    let column = 0, row = Infinity;
    for (let start = 0; start <= width - columns; start++) {
      const candidate = Math.max(...nextRow.slice(start, start + columns));
      if (candidate < row) { column = start; row = candidate; }
    }
    group.forEach((node, i) => {
      const localRow = Math.floor(i / columns);
      const slot = i % columns;
      const localColumn = localRow % 2 ? columns - 1 - slot : slot;
      moveCard(node, (column + localColumn + .5) * step.x, top + (row + localRow) * step.y);
    });
    nextRow.fill(row + rows, column, column + columns);
  }
}

export function cardLink(a, b) {
  const dx = b.layout_x - a.layout_x, dy = b.layout_y - a.layout_y;
  if (!dx && !dy) return null;
  const trim = Math.min((cardSize.width / 2 + 3) / Math.abs(dx), (cardSize.height / 2 + 3) / Math.abs(dy));
  return {
    x1: a.layout_x + trim * dx, y1: a.layout_y + trim * dy,
    x2: b.layout_x - trim * dx, y2: b.layout_y - trim * dy,
  };
}

/** Display geometry for the shared workbench network canvas. */
export const cardSize = { width: 168, height: 122 };
const step = { x: cardSize.width + 108, y: cardSize.height + 90 };
const clearance = 54;
const manualGap = 10;

const placed = node => Number.isFinite(node?.layout_x) && Number.isFinite(node?.layout_y);

export function cardsOverlap(a, b, gap = clearance) {
  return Math.abs(a.layout_x - b.layout_x) < cardSize.width + gap - 1e-7
    && Math.abs(a.layout_y - b.layout_y) < cardSize.height + gap - 1e-7;
}

function connections(nodes, edges) {
  const neighbors = new Map(nodes.map(node => [node.ligand_id, new Set()]));
  for (const { source_id, target_id } of edges) {
    neighbors.get(source_id)?.add(target_id);
    neighbors.get(target_id)?.add(source_id);
  }
  return neighbors;
}

function connectedGroups(nodes, neighbors) {
  const byId = new Map(nodes.map(node => [node.ligand_id, node]));
  const order = (a, b) => neighbors.get(b).size - neighbors.get(a).size || a.localeCompare(b);
  const seen = new Set();
  const groups = [];
  for (const id of [...byId.keys()].sort(order)) {
    if (seen.has(id)) continue;
    const queue = [id];
    seen.add(id);
    for (const member of queue) {
      for (const neighbor of [...neighbors.get(member)].sort(order)) {
        if (!byId.has(neighbor) || seen.has(neighbor)) continue;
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

export function nearestOpenPosition(position, peers, gap = manualGap) {
  const { layout_x: x, layout_y: y } = position;
  if (!peers.some(peer => cardsOverlap(position, peer, gap))) return position;

  // Along each axis, an overlap ends at a card boundary. Test the closest boundaries first.
  const candidates = [];
  const dx = cardSize.width + gap, dy = cardSize.height + gap;
  for (const peer of peers) {
    if (Math.abs(peer.layout_y - y) < dy) {
      candidates.push({ layout_x: peer.layout_x - dx, layout_y: y }, { layout_x: peer.layout_x + dx, layout_y: y });
    }
    if (Math.abs(peer.layout_x - x) < dx) {
      candidates.push({ layout_x: x, layout_y: peer.layout_y - dy }, { layout_x: x, layout_y: peer.layout_y + dy });
    }
  }
  const distance = location => Math.abs(location.layout_x - x) + Math.abs(location.layout_y - y);
  return candidates.sort((a, b) => distance(a) - distance(b))
    .find(candidate => !peers.some(peer => cardsOverlap(candidate, peer, gap))) ?? position;
}

function componentLayout(group, neighbors, mode, aspect) {
  const columns = Math.min(group.length, Math.ceil(Math.sqrt(group.length * aspect * step.y / step.x)));
  const points = group.map((node, i) => ({x: i % columns, y: Math.floor(i / columns)}));
  if (mode === 'grid' || points.length < 3) return points;

  const indices = new Map(group.map((node, i) => [node.ligand_id, i]));
  const links = group.flatMap((node, i) => [...neighbors.get(node.ligand_id)]
    .map(neighbor => indices.get(neighbor))
    .filter(j => j > i)
    .map(j => [i, j]));

  // Repel nearby cards and pull connected pairs together. Cooling keeps the layout deterministic.
  const iterations = 48;
  for (let iteration = 0; iteration < iterations; iteration++) {
    const delta = points.map(() => ({ x: 0, y: 0 }));
    const applyForce = (i, j, attraction) => {
      const dx = points[j].x - points[i].x;
      const dy = points[j].y - points[i].y;
      const distance = Math.max(0.01, Math.sqrt(dx * dx + dy * dy));
      const scale = attraction ? distance : -1 / (distance * distance);
      delta[i].x += dx * scale;
      delta[i].y += dy * scale;
      delta[j].x -= dx * scale;
      delta[j].y -= dy * scale;
    };
    for (let i = 0; i < points.length; i++) {
      for (let j = i + 1; j < points.length; j++) applyForce(i, j, false);
    }
    for (const [i, j] of links) applyForce(i, j, true);
    const temperature = 0.48 * (1 - iteration / iterations);
    points.forEach((point, i) => {
      const { x, y } = delta[i];
      const scale = temperature / Math.max(temperature, Math.sqrt(x * x + y * y));
      point.x += x * scale;
      point.y += y * scale;
    });
  }
  return points;
}

function componentBox(group, neighbors, mode, aspect) {
  const points = componentLayout(group, neighbors, mode, aspect);
  const positions = [];
  for (const { x, y } of points) {
    positions.push(nearestOpenPosition({ layout_x: x * step.x, layout_y: y * step.y }, positions, clearance));
  }
  const minX = Math.min(...positions.map(p => p.layout_x));
  const minY = Math.min(...positions.map(p => p.layout_y));
  return {
    group, positions, minX, minY,
    width: Math.max(...positions.map(p => p.layout_x)) - minX + step.x,
    height: Math.max(...positions.map(p => p.layout_y)) - minY + step.y,
  };
}

function packBoxes(boxes, aspect) {
  if (!boxes.length) return [];
  const area = boxes.reduce((total, box) => total + box.width * box.height, 0);
  const ideal = Math.sqrt(area * aspect);
  const widest = Math.max(...boxes.map(box => box.width));
  let best = [], bestScale = Infinity;
  // Try several shelf widths and keep the one that allows the largest cards when fitted.
  for (const factor of [0.75, 0.9, 1, 1.15, 1.35, 1.6, 2, 2.5]) {
    const limit = Math.max(ideal * factor, widest);
    let x = 0, y = 0, rowHeight = 0, usedWidth = 0;
    const packed = boxes.map(box => {
      if (x && x + box.width > limit) {
        x = 0;
        y += rowHeight;
        rowHeight = 0;
      }
      const position = { box, x, y };
      x += box.width;
      rowHeight = Math.max(rowHeight, box.height);
      usedWidth = Math.max(usedWidth, x);
      return position;
    });
    const scale = Math.max(usedWidth / aspect, y + rowHeight);
    if (scale < bestScale) {
      best = packed;
      bestScale = scale;
    }
  }
  return best;
}

export function arrangeCards(network, { reset = false, mode = 'connected', aspect = 1.5 } = {}) {
  if (!network?.nodes.length) return;
  const existing = network.nodes.filter(placed);
  const crowded = existing.some((node, i) => existing.slice(i + 1).some(other => cardsOverlap(node, other, 0)));
  const retain = !reset && !crowded;
  const pending = retain ? network.nodes.filter(node => !placed(node)) : network.nodes;
  if (!pending.length) return;

  const neighbors = connections(network.nodes, network.edges);
  const byId = new Map(network.nodes.map(node => [node.ligand_id, node]));
  const occupied = retain ? [...existing] : [];
  const remaining = pending.filter(node => {
    if (!retain) return true;
    const anchor = [...neighbors.get(node.ligand_id)].map(id => byId.get(id)).find(placed);
    if (!anchor) return true;
    const position = nearestOpenPosition(
      { layout_x: anchor.layout_x + step.x, layout_y: anchor.layout_y }, occupied, clearance,
    );
    moveCard(node, position.layout_x, position.layout_y);
    occupied.push(node);
    return false;
  });
  const boxes = connectedGroups(remaining, neighbors).map(group => componentBox(group, neighbors, mode, aspect));
  const left = occupied.length ? Math.min(...occupied.map(node => node.layout_x)) : step.x / 2;
  const top = occupied.length ? Math.max(...occupied.map(node => node.layout_y)) + step.y : step.y / 2;
  for (const { box, x, y } of packBoxes(boxes, aspect)) {
    box.group.forEach((node, i) => moveCard(
      node, left + x + box.positions[i].layout_x - box.minX,
      top + y + box.positions[i].layout_y - box.minY,
    ));
  }
}

export function cardLink(a, b) {
  const dx = b.layout_x - a.layout_x, dy = b.layout_y - a.layout_y;
  const trim = Math.min((cardSize.width / 2 + 3) / Math.abs(dx), (cardSize.height / 2 + 3) / Math.abs(dy));
  if (trim >= 0.5) return null;
  return {
    x1: a.layout_x + trim * dx, y1: a.layout_y + trim * dy,
    x2: b.layout_x - trim * dx, y2: b.layout_y - trim * dy,
  };
}

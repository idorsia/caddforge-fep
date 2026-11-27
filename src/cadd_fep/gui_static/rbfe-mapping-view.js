/** Inspect the numbered atom depictions and exact pairs for one transformation. */
export function createMappingViewer(workspace) {
  const style = document.createElement('link');
  style.rel = 'stylesheet';
  style.href = new URL('./rbfe-mapping-view.css', import.meta.url).href;
  const dialog = document.createElement('dialog');
  dialog.className = 'rbfe-mapping-dialog';
  dialog.setAttribute('aria-label', 'Atom mapping');
  workspace.append(style, dialog);

  function append(parent, tag, text, className) {
    const element = document.createElement(tag);
    if (text) element.textContent = text;
    if (className) element.className = className;
    parent.append(element);
    return element;
  }

  function button(parent, label, action) {
    const control = append(parent, 'button', label, 'btn');
    control.type = 'button';
    control.onclick = action;
    return control;
  }

  return {
    open(edge, first, second, sourceName, targetName, acceptLabel, accept) {
      const pairs = Object.entries(edge.atom_map).sort(([a], [b]) => Number(a) - Number(b));
      dialog.replaceChildren();
      const header = append(dialog, 'header', '', 'rbfe-mapping-bar');
      append(header, 'h2', 'Atom mapping');
      const close = button(header, 'Close', () => dialog.close());
      close.autofocus = true;

      const bar = append(dialog, 'div', '', 'rbfe-mapping-bar');
      append(bar, 'p', `Score ${edge.score.toFixed(2)} · ${pairs.length} mapped atoms`);
      const zoomControls = append(bar, 'div', '', 'rbfe-mapping-zoom');
      const zoomOut = button(zoomControls, 'Zoom out', () => setZoom(scale - 1));
      const zoomIn = button(zoomControls, 'Zoom in', () => setZoom(scale + 1));
      const fit = button(zoomControls, 'Fit', () => setZoom(0));
      const zoom = append(zoomControls, 'output');
      const scales = [100, 150, 200, 300];
      let scale = 0;

      append(dialog, 'p', 'Highlighted atoms are mapped. Atom indices start at 0.');
      const diagrams = append(dialog, 'div', '', 'rbfe-mapping-diagrams');
      const viewports = [];
      for (const [role, name, svg] of [['Source', sourceName, first], ['Target', targetName, second]]) {
        const figure = append(diagrams, 'figure');
        const caption = `${role} · ${name}`;
        append(figure, 'figcaption', caption);
        const viewport = append(figure, 'div', '', 'rbfe-mapping-depiction');
        viewport.setAttribute('role', 'region');
        viewport.setAttribute('aria-label', `${caption} diagram`);
        viewports.push(viewport);
        const img = append(viewport, 'img');
        img.src = `data:image/svg+xml;charset=utf-8,${encodeURIComponent(svg)}`;
        img.alt = `Numbered atoms and mapped highlights for ${name}`;
      }

      function setZoom(index) {
        scale = index;
        diagrams.style.setProperty('--rbfe-mapping-zoom', `${scales[scale]}%`);
        zoom.textContent = `${scales[scale]}%`;
        zoomOut.disabled = fit.disabled = scale === 0;
        zoomIn.disabled = scale === scales.length - 1;
        for (const viewport of viewports) {
          viewport.tabIndex = scale ? 0 : -1;
          if (!scale) viewport.scrollTo(0, 0);
        }
      }
      setZoom(0);

      const details = append(dialog, 'details');
      append(details, 'summary', `Atom pairs (${pairs.length})`);
      const table = append(details, 'table');
      table.setAttribute('aria-label', 'Mapped atom indices');
      const headings = append(append(table, 'thead'), 'tr');
      for (const label of ['Source atom', 'Target atom']) append(headings, 'th', label).scope = 'col';
      const rows = append(table, 'tbody');
      for (const [source, target] of pairs) {
        const row = append(rows, 'tr');
        append(row, 'td', String(source));
        append(row, 'td', String(target));
      }
      if (accept) {
        const footer = append(dialog, 'footer', '', 'rbfe-mapping-bar');
        button(footer, acceptLabel, () => {
          dialog.close();
          accept();
        }).classList.add('primary');
      }
      dialog.showModal();
    },
    dispose() {
      if (dialog.open) dialog.close();
    },
  };
}

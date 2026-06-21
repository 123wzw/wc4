const defaultLayers = [
    { name: '衬底 (SiO₂)', n: 1.444, k: 0, d: null, type: 'substrate' },
    { name: '芯层 (Si₃N₄)', n: 2.0,   k: 0, d: 0.5,  type: 'core' },
    { name: '覆盖层 (空气)', n: 1.0,   k: 0, d: null, type: 'cladding' }
];

const MODE_COLORS = [
    { stroke: '#42a5f5', fill: 'rgba(66,165,245,0.18)',  name: '基模 TE₀' },
    { stroke: '#ef5350', fill: 'rgba(239,83,80,0.15)',   name: '一阶模 TE₁' },
    { stroke: '#66bb6a', fill: 'rgba(102,187,106,0.13)', name: '二阶模 TE₂' },
    { stroke: '#ffca28', fill: 'rgba(255,202,40,0.12)',  name: '三阶模 TE₃' },
    { stroke: '#ab47bc', fill: 'rgba(171,71,188,0.12)',  name: '四阶模 TE₄' },
    { stroke: '#26c6da', fill: 'rgba(38,198,218,0.12)',  name: '五阶模 TE₅' }
];

let currentLayers = JSON.parse(JSON.stringify(defaultLayers));
let lastAllModesResult = null;

function renderLayers() {
    const container = document.getElementById('layers-container');
    container.innerHTML = '';

    currentLayers.forEach((layer, idx) => {
        const isSubstrate = layer.type === 'substrate';
        const isCladding = layer.type === 'cladding';
        const canRemove = !isSubstrate && !isCladding && currentLayers.length > 3;

        const row = document.createElement('div');
        row.className = 'layer-row' + (isSubstrate ? ' substrate' : (isCladding ? ' cladding' : ''));

        const typeLabel = isSubstrate ? '衬底层' : (isCladding ? '覆盖层' : (layer.type === 'core' ? '芯层' : '中间层'));

        row.innerHTML = `
            <div class="form-group">
                <div class="layer-type">${typeLabel}</div>
                <label>名称</label>
                <input type="text" value="${layer.name || ''}" data-field="name" data-idx="${idx}" placeholder="名称">
            </div>
            <div class="form-group">
                <div class="layer-type">&nbsp;</div>
                <label>折射率 n</label>
                <input type="number" step="0.001" min="1.0" value="${layer.n}" data-field="n" data-idx="${idx}" placeholder="n">
            </div>
            <div class="form-group">
                <div class="layer-type">&nbsp;</div>
                <label>${isSubstrate || isCladding ? '消光 k (可选)' : '厚度 d (μm)'}</label>
                <input type="number" step="0.001" min="0" value="${isSubstrate || isCladding ? (layer.k || 0) : layer.d}"
                    data-field="${isSubstrate || isCladding ? 'k' : 'd'}" data-idx="${idx}"
                    placeholder="${isSubstrate || isCladding ? '消光系数' : '厚度'}">
            </div>
            <button class="remove-layer-btn" data-idx="${idx}" ${canRemove ? '' : 'disabled'} title="${canRemove ? '删除该层' : '不可删除'}">×</button>
        `;
        container.appendChild(row);
    });

    container.querySelectorAll('input').forEach(input => {
        input.addEventListener('input', (e) => {
            const idx = parseInt(e.target.dataset.idx);
            const field = e.target.dataset.field;
            let val = e.target.value;
            if (field === 'n' || field === 'd' || field === 'k') {
                val = parseFloat(val);
                if (isNaN(val)) val = 0;
            }
            currentLayers[idx][field] = val;
        });
    });

    container.querySelectorAll('.remove-layer-btn').forEach(btn => {
        btn.addEventListener('click', (e) => {
            const idx = parseInt(e.currentTarget.dataset.idx);
            if (idx > 0 && idx < currentLayers.length - 1 && currentLayers.length > 3) {
                currentLayers.splice(idx, 1);
                renderLayers();
            }
        });
    });
}

function addLayer() {
    const beforeLast = currentLayers.length - 1;
    currentLayers.splice(beforeLast, 0, {
        name: `中间层${currentLayers.length - 2}`,
        n: 1.7, k: 0, d: 0.3, type: 'intermediate'
    });
    renderLayers();
}

function resetLayers() {
    currentLayers = JSON.parse(JSON.stringify(defaultLayers));
    renderLayers();
}

function setStatus(text, type) {
    const indicator = document.getElementById('status-indicator');
    indicator.className = 'status-indicator ' + type;
    indicator.textContent = text;
}

function setProgress(show, percent, message) {
    const container = document.getElementById('progress-container');
    const fill = document.getElementById('progress-fill');
    const text = document.getElementById('progress-text');

    if (show) {
        container.style.display = 'block';
        fill.style.width = percent + '%';
        text.textContent = message || '';
    } else {
        container.style.display = 'none';
    }
}

function getParams() {
    const wavelength = parseFloat(document.getElementById('wavelength').value);
    const polarization = parseInt(document.getElementById('polarization').value);
    const xMin = parseFloat(document.getElementById('xMin').value);
    const xMax = parseFloat(document.getElementById('xMax').value);
    const yMin = parseFloat(document.getElementById('yMin').value);
    const yMax = parseFloat(document.getElementById('yMax').value);
    const numPoints = parseInt(document.getElementById('numPoints').value);

    const layers = currentLayers.map(l => ({
        name: l.name, n: l.n, k: l.k || 0, d: l.d
    }));

    return {
        wavelength, polarization,
        xMin, xMax, yMin, yMax,
        numPoints, layers
    };
}

async function compute() {
    const params = getParams();
    const btn = document.getElementById('compute-btn');
    btn.disabled = true;
    setStatus('正在连接计算服务...', 'computing');
    setProgress(true, 0, '准备中...');

    try {
        const response = await fetch('/api/compute/all-modes', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify(params)
        });

        if (!response.ok) {
            const errData = await response.json().catch(() => ({}));
            throw new Error(errData.error || `HTTP ${response.status}`);
        }

        const reader = response.body.getReader();
        const decoder = new TextDecoder();
        let buffer = '';
        let resultData = null;

        while (true) {
            const { done, value } = await reader.read();
            if (done) break;

            buffer += decoder.decode(value, { stream: true });

            const lines = buffer.split('\n');
            buffer = lines.pop() || '';

            for (const line of lines) {
                if (line.startsWith('event: ')) {
                    const eventType = line.slice(7).trim();
                    continue;
                }
                if (line.startsWith('data: ')) {
                    const jsonStr = line.slice(6);
                    try {
                        const eventData = JSON.parse(jsonStr);

                        if (eventData.phase !== undefined) {
                            const pct = eventData.phase === 'scanning'
                                ? Math.round(eventData.progress * 0.3)
                                : eventData.phase === 'computing_field'
                                    ? 30 + Math.round(eventData.progress * 0.7)
                                    : 100;

                            setProgress(true, pct, eventData.message || '');

                            if (eventData.phase === 'scanning') {
                                setStatus('扫描本征模式...', 'computing');
                            } else if (eventData.phase === 'computing_field') {
                                setStatus(`计算模式 ${eventData.currentMode} 场分布...`, 'computing');
                            }
                        }

                        if (eventData.modes !== undefined) {
                            setStatus(`发现 ${eventData.count} 个导模，开始场分布计算...`, 'computing');
                        }

                        if (eventData.modes || eventData.modesFound) {
                            const modes = eventData.modes || eventData.modesFound;
                            if (modes && modes.length > 0) {
                                setStatus(`发现 ${modes.length} 个导模，计算场分布中...`, 'computing');
                            }
                        }

                        if (eventData.modes && eventData.modes.length >= 0) {
                            resultData = eventData;
                        }
                    } catch (e) {
                    }
                }
            }
        }

        if (!resultData) {
            throw new Error('未收到计算结果');
        }

        lastAllModesResult = resultData;
        updateAllModesResults(resultData);
        drawMultiMode1D(resultData);
        updateHeatmapModeSelector(resultData);
        drawHeatmapFromResult(resultData, 0);

        setProgress(false, 0, '');
        setStatus(`✓ 计算完成 (${resultData.computeTimeMs} ms) — ${resultData.modes.length} 个导模`, 'success');

    } catch (err) {
        console.error(err);
        setProgress(false, 0, '');
        setStatus('✗ 错误: ' + err.message, 'error');
    } finally {
        btn.disabled = false;
    }
}

function updateAllModesResults(data) {
    document.getElementById('res-k0').textContent = (data.k0 || (2 * Math.PI / data.wavelength)).toExponential(4);
    document.getElementById('res-modes').textContent = data.modes.length;
    document.getElementById('res-time').textContent = data.computeTimeMs + ' ms';

    if (data.modes.length > 0) {
        document.getElementById('res-neff').textContent = data.modes[0].neff.toFixed(8);
        document.getElementById('res-beta').textContent = data.modes[0].beta.toExponential(4);
    }

    const modesList = document.getElementById('modes-list');
    const modesValues = document.getElementById('modes-values');

    if (data.modes.length > 0) {
        modesList.style.display = 'block';
        modesValues.innerHTML = data.modes.map((m, i) => {
            const colorDot = `<span style="display:inline-block;width:10px;height:10px;border-radius:50%;background:${MODE_COLORS[i % MODE_COLORS.length].stroke};margin-right:4px;vertical-align:middle;"></span>`;
            return `<span title="模式 ${i} — n_eff=${m.neff.toFixed(8)}">${colorDot}模${i}: ${m.neff.toFixed(6)}</span>`;
        }).join('&nbsp;&nbsp;|&nbsp;&nbsp;');
    } else {
        modesList.style.display = 'none';
    }
}

function updateHeatmapModeSelector(data) {
    const select = document.getElementById('heatmap-mode-select');
    select.innerHTML = '';
    data.modes.forEach((m, i) => {
        const opt = document.createElement('option');
        opt.value = i;
        const pol = data.polarization || 'TE';
        const sub = i === 0 ? '₀' : i === 1 ? '₁' : i === 2 ? '₂' : i === 3 ? '₃' : `₄`;
        opt.textContent = `${pol}${sub} (n_eff=${m.neff.toFixed(4)})`;
        select.appendChild(opt);
    });
}

function getNormalizedIntensity(modeData, method) {
    const raw = modeData.intensity;
    if (method === 'power') {
        const powerIntegral = modeData.powerIntegral;
        if (powerIntegral > 0) {
            return raw.map(v => v / powerIntegral);
        }
    }
    return [...raw];
}

function getNormalizedEreal(modeData, method) {
    const raw = modeData.eReal;
    if (method === 'power') {
        const powerIntegral = modeData.powerIntegral;
        if (powerIntegral > 0) {
            const sqrtP = Math.sqrt(powerIntegral);
            return raw.map(v => v / sqrtP);
        }
    }
    return [...raw];
}

function drawMultiMode1D(data) {
    const canvas = document.getElementById('chart1D');
    const ctx = canvas.getContext('2d');
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = '#0a0f1c';
    ctx.fillRect(0, 0, W, H);

    const padding = { top: 40, right: 30, bottom: 50, left: 55 };
    const plotW = W - padding.left - padding.right;
    const plotH = H - padding.top - padding.bottom;

    const xGrid = data.xGrid;
    if (!xGrid || xGrid.length === 0) return;

    const xMin = xGrid[0];
    const xMax = xGrid[xGrid.length - 1];

    const normMethod = document.getElementById('normalization').value;

    let globalYMax = 0;
    const normalizedModes = data.modes.map(m => {
        const ni = getNormalizedIntensity(m, normMethod);
        const ne = getNormalizedEreal(m, normMethod);
        for (let i = 0; i < ni.length; i++) {
            if (ni[i] > globalYMax) globalYMax = ni[i];
        }
        return { intensity: ni, eReal: ne, neff: m.neff };
    });

    if (normMethod === 'peak') globalYMax = 1.0;
    if (globalYMax <= 0) globalYMax = 1.0;
    const yMax = globalYMax * 1.05;

    const xToPx = (x) => padding.left + (x - xMin) / (xMax - xMin) * plotW;
    const yToPx = (y) => padding.top + plotH - (y / yMax) * plotH;

    ctx.strokeStyle = 'rgba(100, 150, 255, 0.1)';
    ctx.lineWidth = 1;

    const yTicks = 5;
    for (let i = 0; i <= yTicks; i++) {
        const y = (i / yTicks) * yMax;
        const py = yToPx(y);
        ctx.beginPath();
        ctx.moveTo(padding.left, py);
        ctx.lineTo(padding.left + plotW, py);
        ctx.stroke();

        ctx.fillStyle = '#8fa4cc';
        ctx.font = '11px Consolas';
        ctx.textAlign = 'right';
        ctx.textBaseline = 'middle';
        ctx.fillText(y.toFixed(2), padding.left - 8, py);
    }

    const xStep = (xMax - xMin) / 6;
    for (let x = xMin; x <= xMax + 1e-9; x += xStep) {
        const px = xToPx(x);
        ctx.beginPath();
        ctx.moveTo(px, padding.top);
        ctx.lineTo(px, padding.top + plotH);
        ctx.stroke();

        ctx.fillStyle = '#8fa4cc';
        ctx.font = '11px Consolas';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'top';
        ctx.fillText(x.toFixed(1), px, padding.top + plotH + 8);
    }

    if (data.layers) {
        let xPos = 0;
        for (let i = 1; i < data.layers.length - 1; i++) {
            const layer = data.layers[i];
            const boundaryX = xPos;
            const px = xToPx(boundaryX);
            ctx.strokeStyle = 'rgba(239, 83, 80, 0.5)';
            ctx.lineWidth = 1.5;
            ctx.setLineDash([6, 4]);
            ctx.beginPath();
            ctx.moveTo(px, padding.top);
            ctx.lineTo(px, padding.top + plotH);
            ctx.stroke();
            ctx.setLineDash([]);

            if (layer.d !== undefined && layer.d !== null) {
                const midX = xToPx(boundaryX + layer.d / 2);
                ctx.fillStyle = 'rgba(239, 83, 80, 0.85)';
                ctx.font = 'bold 10px Consolas';
                ctx.textAlign = 'center';
                ctx.fillText(`${layer.name}: n=${layer.n}`, midX, padding.top + 14);
            }
            xPos += layer.d;
        }
        const endPx = xToPx(xPos);
        ctx.strokeStyle = 'rgba(239, 83, 80, 0.5)';
        ctx.lineWidth = 1.5;
        ctx.setLineDash([6, 4]);
        ctx.beginPath();
        ctx.moveTo(endPx, padding.top);
        ctx.lineTo(endPx, padding.top + plotH);
        ctx.stroke();
        ctx.setLineDash([]);
    }

    normalizedModes.forEach((mode, idx) => {
        const color = MODE_COLORS[idx % MODE_COLORS.length];

        ctx.strokeStyle = color.stroke;
        ctx.lineWidth = 2.0;
        ctx.beginPath();
        for (let i = 0; i < xGrid.length; i++) {
            const px = xToPx(xGrid[i]);
            const py = yToPx(mode.intensity[i]);
            if (i === 0) ctx.moveTo(px, py);
            else ctx.lineTo(px, py);
        }
        ctx.stroke();

        ctx.lineTo(xToPx(xGrid[xGrid.length - 1]), yToPx(0));
        ctx.lineTo(xToPx(xGrid[0]), yToPx(0));
        ctx.closePath();
        ctx.fillStyle = color.fill;
        ctx.fill();
    });

    const showReal = document.getElementById('show-real').checked;
    if (showReal && data.modes.length > 0) {
        const primaryMode = normalizedModes[0];
        const eReal = primaryMode.eReal;
        ctx.strokeStyle = '#ffca28';
        ctx.lineWidth = 1.0;
        ctx.globalAlpha = 0.6;
        ctx.beginPath();

        let eMax = 0;
        for (let i = 0; i < eReal.length; i++) {
            if (Math.abs(eReal[i]) > eMax) eMax = Math.abs(eReal[i]);
        }
        if (eMax === 0) eMax = 1;

        for (let i = 0; i < xGrid.length; i++) {
            const px = xToPx(xGrid[i]);
            const eNorm = eReal[i] / eMax;
            const py = yToPx(eNorm * yMax * 0.5 + yMax * 0.5);
            if (i === 0) ctx.moveTo(px, py);
            else ctx.lineTo(px, py);
        }
        ctx.stroke();
        ctx.globalAlpha = 1;
    }

    ctx.strokeStyle = 'rgba(143, 164, 204, 0.4)';
    ctx.lineWidth = 1;
    ctx.strokeRect(padding.left, padding.top, plotW, plotH);

    ctx.fillStyle = '#a8bbe0';
    ctx.font = '12px Segoe UI';
    ctx.textAlign = 'center';
    ctx.fillText('横向位置 x (μm)', padding.left + plotW / 2, H - 12);

    ctx.save();
    ctx.translate(14, padding.top + plotH / 2);
    ctx.rotate(-Math.PI / 2);
    const yLabel = normMethod === 'power' ? '功率归一化 |E|²' : '归一化电场幅值 |E|²';
    ctx.fillText(yLabel, 0, 0);
    ctx.restore();

    const pol = data.polarization || 'TE';
    const normLabel = normMethod === 'power' ? '功率归一化' : '峰值归一化';
    const titleText = `|E(x)|² 多模对比  |  ${pol}  ${normLabel}  |  ${data.modes.length} 个导模`;
    ctx.fillStyle = '#c5d4f0';
    ctx.font = 'bold 13px Segoe UI';
    ctx.textAlign = 'left';
    ctx.fillText(titleText, padding.left, 22);

    update1DLegend(data);
}

function update1DLegend(data) {
    const legend = document.getElementById('legend-1d');
    legend.innerHTML = '';

    data.modes.forEach((m, i) => {
        const color = MODE_COLORS[i % MODE_COLORS.length];
        const pol = data.polarization || 'TE';
        const sub = i === 0 ? '₀' : i === 1 ? '₁' : i === 2 ? '₂' : i === 3 ? '₃' : `₄`;
        const item = document.createElement('span');
        item.className = 'legend-item';
        item.innerHTML = `<span class="swatch mode-swatch" style="background:${color.stroke};"></span> ${pol}${sub} (n_eff=${m.neff.toFixed(4)})`;
        legend.appendChild(item);
    });

    const boundaryItem = document.createElement('span');
    boundaryItem.className = 'legend-item';
    boundaryItem.innerHTML = '<span class="swatch layer-boundary"></span> 层边界';
    legend.appendChild(boundaryItem);

    const showReal = document.getElementById('show-real').checked;
    if (showReal) {
        const realItem = document.createElement('span');
        realItem.className = 'legend-item';
        realItem.innerHTML = '<span class="swatch real-part"></span> Re(E) 基模';
        legend.appendChild(realItem);
    }
}

function drawHeatmapFromResult(data, modeIndex) {
    const canvas = document.getElementById('heatmap');
    const ctx = canvas.getContext('2d');
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = '#0a0f1c';
    ctx.fillRect(0, 0, W, H);

    if (!data.modes || modeIndex >= data.modes.length) return;

    const mode = data.modes[modeIndex];
    const field2D = mode.intensity2D;
    if (!field2D) return;

    const padding = { top: 35, right: 30, bottom: 55, left: 55 };
    const plotW = W - padding.left - padding.right;
    const plotH = H - padding.top - padding.bottom;

    const numX = data.numX || 600;
    const numY = data.numY || 200;

    const xMin = data.xMin;
    const xMax = data.xMax;
    const yMin = data.yMin;
    const yMax = data.yMax;

    const colormapName = document.getElementById('colormap').value;
    const colormap = getColormap(colormapName);

    const imgData = ctx.createImageData(plotW, plotH);
    const dataArr = imgData.data;

    for (let py = 0; py < plotH; py++) {
        const yNorm = 1 - (py / (plotH - 1));
        const yIdx = Math.floor(yNorm * (numY - 1));

        for (let px = 0; px < plotW; px++) {
            const xNorm = px / (plotW - 1);
            const xIdx = Math.floor(xNorm * (numX - 1));
            const val = field2D[yIdx * numX + xIdx] || 0;

            const [r, g, b] = colormap(val);
            const offset = (py * plotW + px) * 4;
            dataArr[offset] = r;
            dataArr[offset + 1] = g;
            dataArr[offset + 2] = b;
            dataArr[offset + 3] = 255;
        }
    }

    const tempCanvas = document.createElement('canvas');
    tempCanvas.width = plotW;
    tempCanvas.height = plotH;
    const tempCtx = tempCanvas.getContext('2d');
    tempCtx.putImageData(imgData, 0, 0);

    ctx.imageSmoothingEnabled = true;
    ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(tempCanvas, padding.left, padding.top, plotW, plotH);

    ctx.strokeStyle = 'rgba(100, 150, 255, 0.12)';
    ctx.lineWidth = 1;

    for (let i = 0; i <= 6; i++) {
        const t = i / 6;
        const px = padding.left + t * plotW;
        ctx.beginPath();
        ctx.moveTo(px, padding.top);
        ctx.lineTo(px, padding.top + plotH);
        ctx.stroke();

        if (i < 6) {
            ctx.beginPath();
            ctx.moveTo(padding.left, padding.top + i * plotH / 6);
            ctx.lineTo(padding.left + plotW, padding.top + i * plotH / 6);
            ctx.stroke();
        }
    }

    const showContours = document.getElementById('show-contours').checked;
    if (showContours && data.layers) {
        let xPos = 0;
        for (let i = 1; i < data.layers.length - 1; i++) {
            const layer = data.layers[i];
            const boundaryX = xPos;
            const xNormStart = (boundaryX - xMin) / (xMax - xMin);
            if (xNormStart >= 0 && xNormStart <= 1) {
                const px = padding.left + xNormStart * plotW;
                ctx.strokeStyle = 'rgba(239, 83, 80, 0.85)';
                ctx.lineWidth = 2;
                ctx.setLineDash([8, 5]);
                ctx.beginPath();
                ctx.moveTo(px, padding.top);
                ctx.lineTo(px, padding.top + plotH);
                ctx.stroke();
                ctx.setLineDash([]);

                if (layer.d !== undefined && layer.d !== null) {
                    const xNormMid = (boundaryX + layer.d / 2 - xMin) / (xMax - xMin);
                    if (xNormMid >= 0 && xNormMid <= 1) {
                        const midPx = padding.left + xNormMid * plotW;
                        ctx.fillStyle = 'rgba(239, 83, 80, 0.95)';
                        ctx.font = 'bold 11px Consolas';
                        ctx.textAlign = 'center';
                        ctx.fillText(`${layer.name} n=${layer.n}`, midPx, padding.top - 8);
                    }
                }
            }
            xPos += layer.d;
        }
        const endXNorm = (xPos - xMin) / (xMax - xMin);
        if (endXNorm >= 0 && endXNorm <= 1) {
            const endPx = padding.left + endXNorm * plotW;
            ctx.strokeStyle = 'rgba(239, 83, 80, 0.85)';
            ctx.lineWidth = 2;
            ctx.setLineDash([8, 5]);
            ctx.beginPath();
            ctx.moveTo(endPx, padding.top);
            ctx.lineTo(endPx, padding.top + plotH);
            ctx.stroke();
            ctx.setLineDash([]);
        }
    }

    const xStep = (xMax - xMin) / 6;
    ctx.fillStyle = '#8fa4cc';
    ctx.font = '11px Consolas';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    for (let i = 0; i <= 6; i++) {
        const x = xMin + i * xStep;
        const px = padding.left + (i / 6) * plotW;
        ctx.fillText(x.toFixed(1), px, padding.top + plotH + 8);
    }

    const yStep = (yMax - yMin) / 6;
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    for (let i = 0; i <= 6; i++) {
        const y = yMin + i * yStep;
        const py = padding.top + (1 - i / 6) * plotH;
        ctx.fillText(y.toFixed(1), padding.left - 8, py);
    }

    ctx.strokeStyle = 'rgba(143, 164, 204, 0.5)';
    ctx.lineWidth = 1;
    ctx.strokeRect(padding.left, padding.top, plotW, plotH);

    ctx.fillStyle = '#a8bbe0';
    ctx.font = '12px Segoe UI';
    ctx.textAlign = 'center';
    ctx.fillText('横向位置 x (μm)', padding.left + plotW / 2, H - 12);

    ctx.save();
    ctx.translate(14, padding.top + plotH / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText('纵向位置 y (μm)', 0, 0);
    ctx.restore();

    const pol = data.polarization || 'TE';
    const sub = modeIndex === 0 ? '₀' : modeIndex === 1 ? '₁' : modeIndex === 2 ? '₂' : modeIndex === 3 ? '₃' : `₄`;
    const title = `2D 横截面 |E(x,y)|²  |  ${pol}${sub}  n_eff=${mode.neff.toFixed(6)}`;
    ctx.fillStyle = '#c5d4f0';
    ctx.font = 'bold 13px Segoe UI';
    ctx.textAlign = 'left';
    ctx.fillText(title, padding.left, 20);

    drawColorbar(colormap);
}

function viridis(t) {
    t = Math.max(0, Math.min(1, t));
    const t1 = t;
    const vr = (255 * (0.2777 + 0.105 * t1 * t1 + 0.0013 * Math.sin(6.2 * t1)));
    const vg = (255 * (0.005 + 0.65 * Math.pow(t1, 1.5) - 0.2 * t1));
    const vb = (255 * (0.3349 + 0.07 * Math.sin(4.3 * t1 + 0.3) - 0.4 * t1 + 1.1 * Math.pow(t1, 2.5)));
    return [
        Math.max(0, Math.min(255, Math.round(vr * 0.8 + 30 * t1))),
        Math.max(0, Math.min(255, Math.round(vg))),
        Math.max(0, Math.min(255, Math.round(vb + 50 * (1 - t1) * (1 - t1))))
    ];
}

function inferno(t) {
    t = Math.max(0, Math.min(1, t));
    const r = Math.round(255 * (0.001 + 1.5 * Math.pow(t, 1.2) - 0.1 * Math.sin(4 * t)));
    const g = Math.round(255 * (0.001 + 0.6 * Math.pow(t, 2.2) + 0.3 * Math.pow(t, 0.3) - 0.05));
    const b = Math.round(255 * (0.05 + 0.8 * Math.pow(1 - t, 1.8) * (t > 0.3 ? 0 : 1)));
    return [
        Math.max(0, Math.min(255, r)),
        Math.max(0, Math.min(255, g)),
        Math.max(0, Math.min(255, b))
    ];
}

function plasma(t) {
    t = Math.max(0, Math.min(1, t));
    const r = Math.round(255 * (0.05 + 1.3 * Math.pow(t, 1.1)));
    const g = Math.round(255 * (0.02 + 0.3 * Math.pow(t, 1.5) + 0.2 * Math.sin(3.5 * t)));
    const b = Math.round(255 * (0.55 - 0.2 * t + 0.1 * Math.sin(5 * t)));
    return [
        Math.max(0, Math.min(255, r)),
        Math.max(0, Math.min(255, g)),
        Math.max(0, Math.min(255, b))
    ];
}

function hot(t) {
    t = Math.max(0, Math.min(1, t));
    const r = Math.round(255 * Math.min(1, t * 2.0));
    const g = Math.round(255 * Math.max(0, Math.min(1, t * 2.5 - 0.4)));
    const b = Math.round(255 * Math.max(0, Math.min(1, t * 3.0 - 1.8)));
    return [r, g, b];
}

function jet(t) {
    t = Math.max(0, Math.min(1, t));
    let r, g, b;
    if (t < 0.125) { r = 0; g = 0; b = 0.5 + 4 * t; }
    else if (t < 0.375) { r = 0; g = 4 * (t - 0.125); b = 1; }
    else if (t < 0.625) { r = 4 * (t - 0.375); g = 1; b = 1 - 4 * (t - 0.375); }
    else if (t < 0.875) { r = 1; g = 1 - 4 * (t - 0.625); b = 0; }
    else { r = 1 - 4 * (t - 0.875); g = 0; b = 0; }
    return [Math.round(255 * r), Math.round(255 * g), Math.round(255 * b)];
}

function getColormap(name) {
    switch (name) {
        case 'inferno': return inferno;
        case 'plasma': return plasma;
        case 'hot': return hot;
        case 'jet': return jet;
        case 'viridis':
        default: return viridis;
    }
}

function drawColorbar(colormap) {
    const canvas = document.getElementById('colorbar');
    const ctx = canvas.getContext('2d');
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = '#0a0f1c';
    ctx.fillRect(0, 0, W, H);

    const imgData = ctx.createImageData(W, H);
    const dataArr = imgData.data;

    for (let x = 0; x < W; x++) {
        const t = x / (W - 1);
        const [r, g, b] = colormap(t);
        for (let y = 0; y < H; y++) {
            const offset = (y * W + x) * 4;
            dataArr[offset] = r;
            dataArr[offset + 1] = g;
            dataArr[offset + 2] = b;
            dataArr[offset + 3] = 255;
        }
    }

    ctx.putImageData(imgData, 0, 0);
    ctx.strokeStyle = 'rgba(143, 164, 204, 0.5)';
    ctx.lineWidth = 1;
    ctx.strokeRect(0.5, 0.5, W - 1, H - 1);
}

function setupEventListeners() {
    document.getElementById('compute-btn').addEventListener('click', compute);
    document.getElementById('add-layer-btn').addEventListener('click', addLayer);
    document.getElementById('reset-layers-btn').addEventListener('click', resetLayers);

    document.getElementById('colormap').addEventListener('change', () => {
        const colormap = getColormap(document.getElementById('colormap').value);
        drawColorbar(colormap);
        if (lastAllModesResult) {
            const modeIdx = parseInt(document.getElementById('heatmap-mode-select').value) || 0;
            drawHeatmapFromResult(lastAllModesResult, modeIdx);
        }
    });

    document.getElementById('normalization').addEventListener('change', () => {
        if (lastAllModesResult) {
            drawMultiMode1D(lastAllModesResult);
        }
    });

    document.getElementById('show-real').addEventListener('change', () => {
        if (lastAllModesResult) {
            drawMultiMode1D(lastAllModesResult);
        }
    });

    document.getElementById('show-contours').addEventListener('change', () => {
        if (lastAllModesResult) {
            const modeIdx = parseInt(document.getElementById('heatmap-mode-select').value) || 0;
            drawHeatmapFromResult(lastAllModesResult, modeIdx);
        }
    });

    document.getElementById('heatmap-mode-select').addEventListener('change', () => {
        if (lastAllModesResult) {
            const modeIdx = parseInt(document.getElementById('heatmap-mode-select').value) || 0;
            drawHeatmapFromResult(lastAllModesResult, modeIdx);
        }
    });

    window.addEventListener('keydown', (e) => {
        if ((e.ctrlKey || e.metaKey) && e.key === 'Enter') {
            e.preventDefault();
            if (!document.getElementById('compute-btn').disabled) {
                compute();
            }
        }
    });
}

async function quickTest() {
    try {
        const res = await fetch('/api/health');
        if (res.ok) {
            setStatus('后端服务正常，可开始计算', 'idle');
        }
    } catch (e) {
        setStatus('⚠ 后端未连接，请启动服务', 'error');
    }
}

document.addEventListener('DOMContentLoaded', () => {
    renderLayers();
    setupEventListeners();
    quickTest();
    drawColorbar(getColormap('viridis'));

    const canvas = document.getElementById('chart1D');
    const ctx = canvas.getContext('2d');
    ctx.fillStyle = '#0a0f1c';
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.fillStyle = '#5a6a8a';
    ctx.font = '14px Segoe UI';
    ctx.textAlign = 'center';
    ctx.fillText('点击「开始计算」按钮以生成多模电场分布对比', canvas.width / 2, canvas.height / 2);

    const hCanvas = document.getElementById('heatmap');
    const hCtx = hCanvas.getContext('2d');
    hCtx.fillStyle = '#0a0f1c';
    hCtx.fillRect(0, 0, hCanvas.width, hCanvas.height);
    hCtx.fillStyle = '#5a6a8a';
    hCtx.font = '14px Segoe UI';
    hCtx.textAlign = 'center';
    hCtx.fillText('2D 横截面热力图将在计算后显示', hCanvas.width / 2, hCanvas.height / 2);
});

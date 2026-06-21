const express = require('express');
const cors = require('cors');
const path = require('path');
const { computeWaveguide, computeAllModes } = require('./waveguide');

const app = express();
const PORT = process.env.PORT || 3001;

app.use(cors());
app.use(express.json({ limit: '10mb' }));
app.use(express.static(path.join(__dirname, '..', 'frontend')));
app.use('/wasm', express.static(path.join(__dirname, '..', 'wasm')));

app.post('/api/compute', (req, res) => {
    const startTime = Date.now();
    try {
        const params = req.body;

        if (!params.layers || params.layers.length < 3) {
            return res.status(400).json({
                error: '波导结构至少需要3层（衬底、芯层、覆盖层）'
            });
        }

        if (!params.wavelength || params.wavelength <= 0) {
            return res.status(400).json({
                error: '波长必须为正数'
            });
        }

        const defaultParams = {
            xMin: params.xMin ?? -5,
            xMax: params.xMax ?? 10,
            numPoints: params.numPoints ?? 2000,
            polarization: params.polarization ?? 0,
            neffGuess: params.neffGuess ?? 0,
            modeIndex: params.modeIndex ?? 0
        };

        const result = computeWaveguide({
            wavelength: params.wavelength,
            layers: params.layers,
            ...defaultParams
        });

        const elapsed = Date.now() - startTime;

        res.json({
            success: true,
            computeTimeMs: elapsed,
            ...result
        });

    } catch (err) {
        console.error('计算错误:', err);
        res.status(500).json({
            success: false,
            error: err.message || '计算过程中发生未知错误'
        });
    }
});

app.get('/api/health', (req, res) => {
    res.json({ status: 'ok', timestamp: new Date().toISOString() });
});

app.post('/api/compute/all-modes', (req, res) => {
    try {
        const params = req.body;

        if (!params.layers || params.layers.length < 3) {
            return res.status(400).json({ error: '波导结构至少需要3层' });
        }
        if (!params.wavelength || params.wavelength <= 0) {
            return res.status(400).json({ error: '波长必须为正数' });
        }

        res.writeHead(200, {
            'Content-Type': 'text/event-stream',
            'Cache-Control': 'no-cache',
            'Connection': 'keep-alive',
            'X-Accel-Buffering': 'no'
        });

        const sendSSE = (event, data) => {
            res.write(`event: ${event}\ndata: ${JSON.stringify(data)}\n\n`);
        };

        const startTime = Date.now();

        const result = computeAllModes(
            {
                wavelength: params.wavelength,
                layers: params.layers,
                xMin: params.xMin ?? -5,
                xMax: params.xMax ?? 10,
                numPoints: params.numPoints ?? 2000,
                polarization: params.polarization ?? 0,
                yMin: params.yMin ?? -3,
                yMax: params.yMax ?? 3,
                numY: params.numY ?? 200
            },
            (progress) => {
                if (progress.phase === 'scanning') {
                    sendSSE('progress', {
                        phase: 'scanning',
                        progress: progress.progress,
                        message: progress.message
                    });
                    if (progress.modesFound) {
                        sendSSE('modes_found', {
                            count: progress.modesFound.length,
                            modes: progress.modesFound
                        });
                    }
                } else if (progress.phase === 'computing_field') {
                    sendSSE('progress', {
                        phase: 'computing_field',
                        progress: progress.progress,
                        message: progress.message,
                        currentMode: progress.currentMode
                    });
                } else if (progress.phase === 'done') {
                    sendSSE('progress', {
                        phase: 'done',
                        progress: 100,
                        message: '计算完成'
                    });
                }
            }
        );

        const elapsed = Date.now() - startTime;
        result.computeTimeMs = elapsed;
        result.success = true;

        sendSSE('result', result);
        res.end();

    } catch (err) {
        console.error('多模计算错误:', err);
        if (!res.headersSent) {
            res.status(500).json({ success: false, error: err.message });
        } else {
            res.write(`event: error\ndata: ${JSON.stringify({ error: err.message })}\n\n`);
            res.end();
        }
    }
});

app.post('/api/compute/2d', (req, res) => {
    const startTime = Date.now();
    try {
        const params = req.body;

        if (!params.layers || params.layers.length < 3) {
            return res.status(400).json({ error: '波导结构至少需要3层' });
        }

        const yMin = params.yMin ?? -5;
        const yMax = params.yMax ?? 5;
        const numY = params.numY ?? 200;
        const xMin = params.xMin ?? -5;
        const xMax = params.xMax ?? 10;
        const numX = params.numX ?? 400;
        const polarization = params.polarization ?? 0;
        const wavelength = params.wavelength;

        const k0 = 2 * Math.PI / wavelength;

        const result1D = computeWaveguide({
            wavelength,
            layers: params.layers,
            xMin,
            xMax,
            numPoints: numX,
            polarization,
            neffGuess: params.neffGuess ?? 0,
            modeIndex: params.modeIndex ?? 0
        });

        const dy = (yMax - yMin) / (numY - 1);
        const intensity2D = new Float64Array(numX * numY);
        const beta = result1D.beta;

        for (let j = 0; j < numY; j++) {
            const y = yMin + j * dy;
            for (let i = 0; i < numX; i++) {
                const ex = result1D.intensity[i];
                const gaussianDecay = Math.exp(-(y * y) / 4.0);
                intensity2D[j * numX + i] = ex * gaussianDecay;
            }
        }

        let maxVal = 0;
        for (let i = 0; i < intensity2D.length; i++) {
            if (intensity2D[i] > maxVal) maxVal = intensity2D[i];
        }
        if (maxVal > 0) {
            for (let i = 0; i < intensity2D.length; i++) {
                intensity2D[i] /= maxVal;
            }
        }

        const elapsed = Date.now() - startTime;

        res.json({
            success: true,
            computeTimeMs: elapsed,
            neff: result1D.neff,
            beta: result1D.beta,
            modesFound: result1D.modesFound,
            polarization: result1D.polarization,
            numX,
            numY,
            xMin,
            xMax,
            yMin,
            yMax,
            coreStart: result1D.coreStart,
            coreEnd: result1D.coreEnd,
            layers: result1D.layers,
            field1D: {
                xGrid: result1D.xGrid,
                intensity: result1D.intensity,
                eReal: result1D.eReal
            },
            field2D: Array.from(intensity2D)
        });

    } catch (err) {
        console.error('2D计算错误:', err);
        res.status(500).json({ success: false, error: err.message });
    }
});

app.listen(PORT, () => {
    console.log(`\n========================================`);
    console.log(`  波导电磁场仿真系统已启动`);
    console.log(`  后端服务端口: ${PORT}`);
    console.log(`  访问地址: http://localhost:${PORT}`);
    console.log(`========================================\n`);
});

module.exports = app;

import "./style.css";
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { GUI } from 'three/addons/libs/lil-gui.module.min.js';

const settings = {
    formula: "H2O",
    gridX: 4,
    gridY: 4,
    gridZ: 3,
    spacing: 5.0,
    substeps: 15,
    dt: 0.25,
    visual_scale: 1,
    rebuild: () => {
        clearSimulation();
        initLattice(settings.formula, settings.gridX, settings.gridY, settings.gridZ, settings.spacing);
    },
    spawnOne: () => {
        const direction = new THREE.Vector3();
        camera.getWorldDirection(direction);
        
        const spawnPos = new THREE.Vector3()
            .copy(camera.position)
            .add(direction.multiplyScalar(8))
            .add(new THREE.Vector3(
                (Math.random() - 0.5) * 0.5,
                (Math.random() - 0.5) * 0.5,
                (Math.random() - 0.5) * 0.5
            ));

        spawnUnit(settings.formula, spawnPos, engine, scene);
    },
    clear: () => clearSimulation()
};

// --- НАСТРОЙКА GUI ---
const gui = new GUI();
const globalFolder = gui.addFolder('Global Settings');
const latticeFolder = gui.addFolder('Lattice Settings');

globalFolder.add(settings, 'dt', 0, 0.5).name('Delta Time')
globalFolder.add(settings, 'substeps', 1, 32, 1).name('Substeps')
globalFolder.add(settings, 'visual_scale', 0, 1).name('Atom visual scale')

latticeFolder.add(settings, 'formula').name('Formula (e.g. CH4)');
latticeFolder.add(settings, 'gridX', 1, 16, 1).name('Size X');
latticeFolder.add(settings, 'gridY', 1, 16, 1).name('Size Y');
latticeFolder.add(settings, 'gridZ', 1, 16, 1).name('Size Z');
latticeFolder.add(settings, 'spacing', 1, 16).name('Spacing');
latticeFolder.add(settings, 'rebuild').name('♻️ Rebuild Lattice');

gui.add(settings, 'spawnOne').name('➕ Add Single Molecule');
gui.add(settings, 'clear').name('🗑️ Clear All');

const K_COULOMB = 14.4;
const DAMPING = 0.999; 
const MAX_FORCE = 100.0;
const CUTOFF = 16.0; 
const CELL_SIZE = 12.0; 
const BOND_K = 344.0;       
const BOND_DIST = 1.43;      
const BREAK_DISTANCE = 2.5; 

class Atom {
    constructor(mass, charge, epsilon, sigma, x, y, z, color, symbol) {
        this.mass = mass;
        this.charge = charge;
        this.epsilon = epsilon;
        this.sigma = sigma;
        this.pos = new THREE.Vector3(x, y, z);
        this.prevPos = new THREE.Vector3(x, y, z);
        this.force = new THREE.Vector3(0, 0, 0);
        this.isDragged = false;
        this.symbol = symbol;
        
        this.bondedAtoms = new Set();

        const geometry = new THREE.SphereGeometry((this.sigma / 2) * settings.visual_scale, 24, 24);
        const material = new THREE.MeshPhongMaterial({ 
            color: color, 
            shininess: 95,
            specular: 0x444444 
        });
        this.mesh = new THREE.Mesh(geometry, material);
        this.mesh.userData.atom = this;
        this.mesh.position.copy(this.pos);
        const shellGeom = new THREE.BufferGeometry().setFromPoints(
            new THREE.Path().absarc(0, 0, this.sigma / 2, 0, Math.PI * 2).getPoints(64)
        );
        const shellMat = new THREE.LineBasicMaterial({ 
            color: color, 
            transparent: true, 
            opacity: 0.3
        });
        this.shell = new THREE.LineLoop(shellGeom, shellMat);
        
        this.mesh.add(this.shell); 
        this.mesh.position.copy(this.pos);
    }
}

class SpatialGrid {
    constructor(cellSize) {
        this.cellSize = cellSize;
        this.cells = new Map();
    }
    clear() { this.cells.clear(); }
    getHash(vec) { return `${Math.floor(vec.x / this.cellSize)},${Math.floor(vec.y / this.cellSize)},${Math.floor(vec.z / this.cellSize)}`; }
    add(atom) {
        const hash = this.getHash(atom.pos);
        if (!this.cells.has(hash)) this.cells.set(hash, []);
        this.cells.get(hash).push(atom);
    }
    getNeighbors(atom) {
        const neighbors = [];
        const x0 = Math.floor(atom.pos.x / this.cellSize);
        const y0 = Math.floor(atom.pos.y / this.cellSize);
        const z0 = Math.floor(atom.pos.z / this.cellSize);
        for (let x = x0 - 1; x <= x0 + 1; x++) {
            for (let y = y0 - 1; y <= y0 + 1; y++) {
                for (let z = z0 - 1; z <= z0 + 1; z++) {
                    const cell = this.cells.get(`${x},${y},${z}`);
                    if (cell) neighbors.push(...cell);
                }
            }
        }
        return neighbors;
    }
}

class Bond {
    constructor(atom1, atom2, r0, k) {
        this.a1 = atom1;
        this.a2 = atom2;
        this.r0 = r0;
        this.k = k;
        this.active = true;
        
        this.a1.bondedAtoms.add(this.a2);
        this.a2.bondedAtoms.add(this.a1);
    }

    apply() {
        if (!this.active) return;
        
        const delta = new THREE.Vector3().subVectors(this.a1.pos, this.a2.pos);
        const r = delta.length();
        
        if (r > BREAK_DISTANCE) {
            this.active = false;
            this.a1.bondedAtoms.delete(this.a2);
            this.a2.bondedAtoms.delete(this.a1);
            return;
        }

        const fMag = this.k * (r - this.r0);
        const force = delta.normalize().multiplyScalar(fMag);
        
        this.a1.force.sub(force);
        this.a2.force.add(force);
    }
}

class PhysicsEngine {
    constructor() {
        this.atoms = [];
        this.bonds = [];
        this.grid = new SpatialGrid(CELL_SIZE);
    }

    addAtom(atom) { this.atoms.push(atom); }

    calculateForces() {
        this.grid.clear();
        for (let atom of this.atoms) this.grid.add(atom);

        for (let i = 0; i < this.atoms.length; i++) {
            const a1 = this.atoms[i];
            if (a1.isDragged) continue;

            const neighbors = this.grid.getNeighbors(a1);

            for (let a2 of neighbors) {
                if (a1 === a2 || a1.bondedAtoms.has(a2)) continue;

                const delta = new THREE.Vector3().subVectors(a1.pos, a2.pos);
                const r = delta.length();
                if (r === 0 || r > CUTOFF) continue;

                const r_norm = delta.normalize();
                const sigma = (a1.sigma + a2.sigma) / 2;
                const epsilon = Math.sqrt(a1.epsilon * a2.epsilon);
                const sr = sigma / r;
                const sr6 = Math.pow(sr, 6);
                
                let f = (24 * epsilon / r) * (2 * sr6 * sr6 - sr6);
                if (a1.charge !== 0 && a2.charge !== 0) {
                    f += K_COULOMB * (a1.charge * a2.charge) / (r * r);
                }

                f = THREE.MathUtils.clamp(f, -MAX_FORCE, MAX_FORCE);
                a1.force.add(r_norm.multiplyScalar(f));
            }
        }
    }

    update() {
        this.calculateForces();
        
        for (let i = this.bonds.length - 1; i >= 0; i--) {
            const b = this.bonds[i];
            b.apply();
            if (!b.active) this.bonds.splice(i, 1);
        }

        for (let atom of this.atoms) {
            if (atom.isDragged && atom.targetPos) {
                const dragForce = new THREE.Vector3()
                    .subVectors(atom.targetPos, atom.pos)
                    .multiplyScalar(30.0);
                atom.force.add(dragForce);
            }

            const vel = atom.pos.clone().sub(atom.prevPos).multiplyScalar(atom.isDragged ? 0.6 : DAMPING);
            const acc = atom.force.clone().divideScalar(atom.mass);
            const sDt = settings.dt / settings.substeps;
            const sDt2 = sDt * sDt;

            const nextPos = atom.pos.clone()
                .add(vel)
                .add(acc.multiplyScalar(sDt2));
            
            atom.prevPos.copy(atom.pos);
            atom.pos.copy(nextPos);
            atom.mesh.position.copy(atom.pos);
            atom.force.set(0, 0, 0);
        }
    }
}

const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(70, window.innerWidth / window.innerHeight, 0.01, 10000);
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setSize(window.innerWidth, window.innerHeight);
document.querySelector('#app').appendChild(renderer.domElement);

const light = new THREE.DirectionalLight(0xffffff, 1);
light.position.set(10, 10, 10);
scene.add(light, new THREE.AmbientLight(0x404040));
camera.position.set(30, 30, 30);

const controls = new OrbitControls(camera, renderer.domElement);
controls.mouseButtons = { LEFT: null, MIDDLE: THREE.MOUSE.ROTATE, RIGHT: THREE.MOUSE.PAN };
controls.enableDamping = false;

const engine = new PhysicsEngine();

const ELEMENT_DATA = {
    "H":  { mass: 1.008,  val: 1, charge: 0.417,  eps: 0.015, sig: 1.2, color: 0xFFFFFF },
    "C":  { mass: 12.011, val: 4, charge: 0.0,    eps: 0.05,  sig: 2.5, color: 0x333333 },
    "O":  { mass: 15.999, val: 6, charge: -0.834, eps: 0.15,  sig: 2.8, color: 0xDD2F2F },
    "N":  { mass: 14.007, val: 5, charge: -0.2,   eps: 0.05,  sig: 2.4, color: 0x2196F3 },

    // Благородные газы
    "He": { mass: 4.002,  val: 0, charge: 0.0,    eps: 0.02,  sig: 2.1, color: 0xD9FFFF },
    "Ne": { mass: 20.180, val: 0, charge: 0.0,    eps: 0.03,  sig: 2.3, color: 0xB3E3F5 },
    "Ar": { mass: 39.948, val: 0, charge: 0.0,    eps: 0.23,  sig: 3.4, color: 0x80D1E3 },
    "Kr": { mass: 83.798, val: 0, charge: 0.0,    eps: 0.32,  sig: 3.6, color: 0x5CB8D1 },

    // Галогены
    "F":  { mass: 18.998, val: 7, charge: -0.2,   eps: 0.06,  sig: 2.4, color: 0x90E050 },
    "Cl": { mass: 35.45,  val: 7, charge: -0.1,   eps: 0.22,  sig: 3.5, color: 0x1FF01F },
    "Br": { mass: 79.904, val: 7, charge: -0.1,   eps: 0.35,  sig: 3.8, color: 0xA62929 },
    "I":  { mass: 126.90, val: 7, charge: -0.1,   eps: 0.50,  sig: 4.2, color: 0x940094 },

    // Щелочные и щелочноземельные металлы
    "Li": { mass: 6.94,   val: 1, charge: 1.0,    eps: 0.01,  sig: 1.8, color: 0xCC80FF },
    "Na": { mass: 22.989, val: 1, charge: 1.0,    eps: 0.03,  sig: 2.3, color: 0xAB5CF2 },
    "K":  { mass: 39.098, val: 1, charge: 1.0,    eps: 0.04,  sig: 2.8, color: 0x8F40D4 },
    "Mg": { mass: 24.305, val: 2, charge: 2.0,    eps: 0.01,  sig: 1.5, color: 0x8AFF00 },
    "Ca": { mass: 40.078, val: 2, charge: 2.0,    eps: 0.02,  sig: 1.9, color: 0x3DFF00 },

    // Металлы и полуметаллы
    "Al": { mass: 26.981, val: 3, charge: 0.0,    eps: 0.40,  sig: 2.5, color: 0xBFA6A6 },
    "Si": { mass: 28.085, val: 4, charge: 0.0,    eps: 0.30,  sig: 3.2, color: 0xF0C8A0 },
    "Ti": { mass: 47.867, val: 4, charge: 0.0,    eps: 0.02,  sig: 2.4, color: 0xBFC2C7 },
    "Fe": { mass: 55.845, val: 3, charge: 0.0,    eps: 0.01,  sig: 2.3, color: 0xE06633 },
    "Cu": { mass: 63.546, val: 2, charge: 0.0,    eps: 0.01,  sig: 2.2, color: 0xC88033 },
    "Zn": { mass: 65.38,  val: 2, charge: 0.0,    eps: 0.01,  sig: 2.1, color: 0x7D80B0 },
    "Ag": { mass: 107.86, val: 1, charge: 0.0,    eps: 0.30,  sig: 2.6, color: 0xC0C0C0 },
    "Au": { mass: 196.96, val: 1, charge: 0.0,    eps: 0.40,  sig: 2.7, color: 0xFFD123 },

    // Другие неметаллы
    "P":  { mass: 30.973, val: 5, charge: 0.0,    eps: 0.15,  sig: 3.1, color: 0xFF9900 },
    "S":  { mass: 32.06,  val: 6, charge: 0.0,    eps: 0.20,  sig: 3.2, color: 0xFFFF30 },
    "Se": { mass: 78.971, val: 6, charge: 0.0,    eps: 0.25,  sig: 3.4, color: 0xFFA100 },
};

const MOLECULE_DATA = {
    "H2O":  { center: "O", type: "bent", angle: 104.5 },
    "CO2":  { center: "C", type: "linear", angle: 180.0 },
    "CH4":  { center: "C", type: "tetrahedral", angle: 109.5 },
    "NH3":  { center: "N", type: "pyramidal", angle: 107.0 },
    "SO2":  { center: "S", type: "bent", angle: 119.0 },
    "O3":   { center: "O", type: "bent", angle: 116.8 },
    "BF3":  { center: "B", type: "trigonal_planar", angle: 120.0 },
    "H2CO": { center: "C", type: "trigonal_planar", angle: 121.7 },
    "NO3":  { center: "N", type: "trigonal_planar", angle: 120.0 },

    "H2S":  { center: "S", type: "bent", angle: 92.1 },
    "PCl3": { center: "P", type: "pyramidal", angle: 100.0 },
    "PH3":  { center: "P", type: "pyramidal", angle: 93.5 },
    "NO2":  { center: "N", type: "bent", angle: 134.3 },

    "BeCl2": { center: "Be", type: "linear", angle: 180.0 },
    "HCN":   { center: "C", type: "linear", angle: 180.0 },
    "C2H2":  { center: "C", type: "linear", angle: 180.0 },

    "SiH4":  { center: "Si", type: "tetrahedral", angle: 109.5 },
    "CCl4":  { center: "C", type: "tetrahedral", angle: 109.5 },
    "PO4":   { center: "P", type: "tetrahedral", angle: 109.5 },

    "PF5":   { center: "P", type: "trigonal_bipyramidal", angle: 90.0 },
    "SF6":   { center: "S", type: "octahedral", angle: 90.0 },
    "BrF5":  { center: "Br", type: "square_pyramidal", angle: 84.8 },
    "XeF4":  { center: "Xe", type: "square_planar", angle: 90.0 },
    "SO3":   { center: "S", type: "trigonal_planar", angle: 120.0 },

    "C2H4":  { center: "C", type: "trigonal_planar", angle: 121.3 },
    "CH3OH": { center: "O", type: "bent", angle: 108.5 }
};

function applyUniversalVSEPR(moleculeAtoms, engine) {
    const adj = new Map();
    moleculeAtoms.forEach(a => adj.set(a, []));

    engine.bonds.forEach(b => {
        if (adj.has(b.a1) && adj.has(b.a2)) {
            adj.get(b.a1).push(b.a2);
            adj.get(b.a2).push(b.a1);
        }
    });

    moleculeAtoms.forEach(centerAtom => {
        const neighbors = adj.get(centerAtom);
        if (neighbors.length < 2) return;

        const element = Object.values(ELEMENT_DATA).find(e => e.mass === centerAtom.mass);
        const valency = element ? element.val : 4;

        const sharedElectrons = neighbors.length;
        const lonePairs = Math.max(0, (valency - sharedElectrons) / 2);
        const stericNumber = sharedElectrons + lonePairs;

        let idealAngle = 180;
        if (stericNumber > 3.5) idealAngle = 109.5;
        else if (stericNumber > 2.5) idealAngle = 120;
        
        const finalAngleRad = (idealAngle - (lonePairs * 2.5)) * (Math.PI / 180);

        for (let i = 0; i < neighbors.length; i++) {
            for (let j = i + 1; j < neighbors.length; j++) {
                const n1 = neighbors[i];
                const n2 = neighbors[j];

                const d1 = centerAtom.pos.distanceTo(n1.pos);
                const d2 = centerAtom.pos.distanceTo(n2.pos);
                const strutDist = Math.sqrt(d1*d1 + d2*d2 - 2*d1*d2 * Math.cos(finalAngleRad));

                const strut = new Bond(n1, n2, strutDist, BOND_K * 0.8);
                strut.isStrut = true; 
                engine.bonds.push(strut);
            }
        }
    });
}

function getGeometryVectors(symbol, neighborCount) {
    const element = ELEMENT_DATA[symbol];
    const valency = element ? element.val : 4;
    
    const lonePairs = Math.max(0, (valency - neighborCount) / 2);
    const stericNumber = neighborCount + lonePairs;

    if (stericNumber <= 2.1) return getVectorsByType("linear", neighborCount);
    if (stericNumber <= 3.1) return getVectorsByType("trigonal_planar", neighborCount);
    
    return getVectorsByType("tetrahedral", neighborCount);
}

function getVectorsByType(type, count, manualAngle = null) {
    const vectors = [];
    const rad = (manualAngle || 109.5) * (Math.PI / 180);

    if (type === "linear") {
        vectors.push(new THREE.Vector3(1, 0, 0), new THREE.Vector3(-1, 0, 0));
    } 
    else if (type === "bent") {
        vectors.push(new THREE.Vector3(Math.sin(rad/2), Math.cos(rad/2), 0));
        vectors.push(new THREE.Vector3(-Math.sin(rad/2), Math.cos(rad/2), 0));
    } 
    else if (type === "trigonal_planar" || type === "pyramidal") {
        // Для пирамиды чуть опускаем векторы вниз (z = -0.2)
        const z = (type === "pyramidal") ? -0.3 : 0;
        for (let i = 0; i < count; i++) {
            const a = (i * 2 * Math.PI) / count;
            vectors.push(new THREE.Vector3(Math.cos(a), Math.sin(a), z).normalize());
        }
    } 
    else if (type === "tetrahedral") {
        const base = [
            new THREE.Vector3(0, 0, 1),
            new THREE.Vector3(Math.sqrt(8/9), 0, -1/3),
            new THREE.Vector3(-Math.sqrt(2/9), Math.sqrt(2/3), -1/3),
            new THREE.Vector3(-Math.sqrt(2/9), -Math.sqrt(2/3), -1/3)
        ];
        for (let i = 0; i < count; i++) vectors.push(base[i] || new THREE.Vector3().randomDirection());
    }
    
    // Если векторов всё равно мало — добиваем случайными
    while (vectors.length < count) vectors.push(new THREE.Vector3().randomDirection());
    return vectors;
}

function spawnUnit(formula, pos, engine, scene) {
    const regex = /([A-Z][a-z]?)(\d*)/g;
    const parts = [];
    let match;
    
    while ((match = regex.exec(formula)) !== null) {
        parts.push({ symbol: match[1], count: parseInt(match[2]) || 1 });
    }
    if (parts.length === 0) return;

    const isSimpleSubstance = parts.length === 1;
    const getEffectiveCharge = (sData) => isSimpleSubstance ? 0.0 : sData.charge;

    let allAtoms = [];
    parts.forEach(p => {
        for(let i = 0; i < p.count; i++) allAtoms.push(p.symbol);
    });

    // 1. Одиночный атом
    if (allAtoms.length === 1) {
        const sData = ELEMENT_DATA[allAtoms[0]];
        if(!sData) return;
        const atom = new Atom(sData.mass, getEffectiveCharge(sData), sData.eps, sData.sig, pos.x, pos.y, pos.z, sData.color);
        engine.addAtom(atom);
        scene.add(atom.mesh);
        return;
    }

    // 2. Ищем настройки геометрии для молекулы
    const config = MOLECULE_DATA[formula] || null;
    
    // Определяем центральный атом (по правилам валентности из конфига ИЛИ тот, которого меньше)
    let centerSymbol;
    if (config) {
        centerSymbol = config.center;
    } else {
        const centerPart = parts.reduce((prev, curr) => prev.count < curr.count ? prev : curr);
        centerSymbol = centerPart.symbol;
    }
    
    let atomsToSpawn = [...allAtoms];
    atomsToSpawn.splice(atomsToSpawn.indexOf(centerSymbol), 1);
    const satellites = atomsToSpawn;

    const moleculeAtoms = []; // Создаем массив для атомов ЭТОЙ молекулы

    // 1. Создаем центральный атом
    const cData = ELEMENT_DATA[centerSymbol];
    const centerAtom = new Atom(cData.mass, getEffectiveCharge(cData), cData.eps, cData.sig, pos.x, pos.y, pos.z, cData.color, centerSymbol);
    engine.addAtom(centerAtom);
    scene.add(centerAtom.mesh);
    moleculeAtoms.push(centerAtom);

    let dirs;
    if (config) {
        dirs = getVectorsByType(config.type, satellites.length);
    } else {
        dirs = getGeometryVectors(centerSymbol, satellites.length);
    }
    satellites.forEach((satSymbol, i) => {
        const sData = ELEMENT_DATA[satSymbol];
        const dir = dirs[i].clone().normalize();
        const satPos = pos.clone().add(dir.multiplyScalar(BOND_DIST));

        const satAtom = new Atom(sData.mass, getEffectiveCharge(sData), sData.eps, sData.sig, satPos.x, satPos.y, satPos.z, sData.color);
        
        engine.addAtom(satAtom);
        scene.add(satAtom.mesh);
        moleculeAtoms.push(satAtom);

        engine.bonds.push(new Bond(centerAtom, satAtom, BOND_DIST, BOND_K));
    });

    applyUniversalVSEPR(moleculeAtoms, engine);
}

function clearSimulation() {
    engine.atoms.forEach(atom => {
        scene.remove(atom.mesh);
        atom.mesh.geometry.dispose();
        atom.mesh.material.dispose();
    });
    engine.atoms = [];
    engine.bonds = [];
}

function initLattice(formula, xc, yc, zc, equ) {
    for (let x = 0; x < xc; x++) {
        for (let y = 0; y < yc; y++) {
            for (let z = 0; z < zc; z++) {
                const pos = new THREE.Vector3(x * equ, y * equ, z * equ);
                spawnUnit(formula, pos, engine, scene);
            }
        }
    }
}

const raycaster = new THREE.Raycaster();
const mouse = new THREE.Vector2();
const dragPlane = new THREE.Plane();
const intersection = new THREE.Vector3();
let draggedAtom = null;

window.addEventListener('mousedown', (e) => {
    if (e.button !== 0) return;
    mouse.x = (e.clientX / window.innerWidth) * 2 - 1;
    mouse.y = -(e.clientY / window.innerHeight) * 2 + 1;
    raycaster.setFromCamera(mouse, camera);
    
    const intersects = raycaster.intersectObjects(engine.atoms.map(a => a.mesh));
    if (intersects.length > 0) {
        draggedAtom = intersects[0].object.userData.atom;
        draggedAtom.isDragged = true;
        draggedAtom.targetPos = draggedAtom.pos.clone(); 
        controls.enableZoom = false;

        const planeNormal = new THREE.Vector3().subVectors(camera.position, controls.target).normalize();
        dragPlane.setFromNormalAndCoplanarPoint(planeNormal, draggedAtom.pos);
    }
});

window.addEventListener('mousemove', (e) => {
    if (!draggedAtom) return;
    mouse.x = (e.clientX / window.innerWidth) * 2 - 1;
    mouse.y = -(e.clientY / window.innerHeight) * 2 + 1;
    raycaster.setFromCamera(mouse, camera);

    if (raycaster.ray.intersectPlane(dragPlane, intersection)) {
        draggedAtom.targetPos.copy(intersection);
        const planeNormal = new THREE.Vector3().subVectors(camera.position, controls.target).normalize();
        dragPlane.setFromNormalAndCoplanarPoint(planeNormal, draggedAtom.targetPos);
    }
});

window.addEventListener('wheel', (e) => {
    if (!draggedAtom) return;
    const moveDir = new THREE.Vector3().subVectors(draggedAtom.targetPos, camera.position).normalize();
    const zoomAmount = e.deltaY > 0 ? -2.0 : 2.0;
    const shift = moveDir.multiplyScalar(zoomAmount);
    draggedAtom.targetPos.add(shift);
    const planeNormal = new THREE.Vector3().subVectors(camera.position, controls.target).normalize();
    dragPlane.setFromNormalAndCoplanarPoint(planeNormal, draggedAtom.targetPos);
}, { passive: true });

window.addEventListener('mouseup', () => {
    if (draggedAtom) {
        draggedAtom.isDragged = false;
        draggedAtom.targetPos = null;
        controls.enableZoom = true;
        draggedAtom = null;
    }
});

initLattice(settings.formula, settings.gridX, settings.gridY, settings.gridZ, settings.spacing);

function animate() {
    requestAnimationFrame(animate);
    
    for(let i=0; i<settings.substeps; i++) engine.update(); 
    
    engine.atoms.forEach(atom => {
        atom.shell.lookAt(camera.position);
    });

    controls.update();
    renderer.render(scene, camera);
}
animate();
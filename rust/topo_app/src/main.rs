//! TerraPos v0.2.0 地形部位划分工具 — Proto-B v2.1 西南区 8 部位桌面工作站 + 无头 CLI
//!
//! 双模式启动:
//! - 默认双击启动 `eframe/egui` 桌面 GUI
//! - 传入 `--cli --dem <in.tif> --out <out_dir>` 以无头模式执行管线并退出

#![windows_subsystem = "windows"]
use eframe::egui;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;
use std::thread::JoinHandle;

// ============================== 设计令牌 ==============================
mod theme {
    use egui::Color32;
    pub const BG_WIN: Color32 = Color32::from_rgb(243, 245, 248);
    pub const BG_PANEL: Color32 = Color32::from_rgb(255, 255, 255);
    pub const BG_CARD: Color32 = Color32::from_rgb(255, 255, 255);
    pub const BG_INPUT: Color32 = Color32::from_rgb(255, 255, 255);
    pub const BG_HOVER: Color32 = Color32::from_rgb(239, 246, 255);
    pub const STROKE: Color32 = Color32::from_rgb(222, 228, 236);
    pub const ACCENT: Color32 = Color32::from_rgb(37, 99, 235);
    pub const ACCENT_DIM: Color32 = Color32::from_rgb(29, 78, 216);
    pub const TEXT: Color32 = Color32::from_rgb(31, 41, 55);
    pub const TEXT_SUB: Color32 = Color32::from_rgb(90, 103, 120);
    pub const TEXT_DIM: Color32 = Color32::from_rgb(150, 160, 175);
    pub const WARN: Color32 = Color32::from_rgb(180, 83, 9);
    pub const OK: Color32 = Color32::from_rgb(22, 130, 93);
    pub const ERR: Color32 = Color32::from_rgb(200, 30, 40);

    pub const SEC: [Color32; 6] = [
        Color32::from_rgb(8, 145, 178),
        Color32::from_rgb(37, 99, 235),
        Color32::from_rgb(22, 163, 74),
        Color32::from_rgb(234, 88, 12),
        Color32::from_rgb(124, 58, 237),
        Color32::from_rgb(100, 116, 139),
    ];

    /// 精确对齐 `Proto-B v2` 官方 8 类名称与 RGBA 调色板
    pub const CLASS_COLORS: [(u8, &str, Color32); 8] = [
        (1, "山间盆地", Color32::from_rgb(27, 158, 119)),
        (2, "宽谷盆地", Color32::from_rgb(56, 168, 224)),
        (3, "丘陵下部", Color32::from_rgb(166, 217, 106)),
        (4, "丘陵中部", Color32::from_rgb(102, 189, 99)),
        (5, "丘陵上部", Color32::from_rgb(26, 152, 80)),
        (6, "山地坡下", Color32::from_rgb(254, 224, 139)),
        (7, "山地坡中", Color32::from_rgb(244, 140, 66)),
        (8, "山地坡上", Color32::from_rgb(215, 48, 39)),
    ];
}

// ============================== 参数模型 ==============================

#[derive(Clone)]
struct Params {
    dem_path: String,
    out_dir: String,
    hill_elev_max_m: f64,
    hill_relief_max_m: f64,
    basin_min_ha: f64,
    basin_min_width_m: f64,
    basin_slope_guard_deg: f64,
    basin_rim_rise_m: f64,
    wide_valley_min_width_m: f64,
    write_diagnostics: bool,
}

impl Params {
    fn defaults() -> Self {
        let d = topo_core::pipeline::Params::default();
        Self {
            dem_path: String::new(),
            out_dir: String::new(),
            hill_elev_max_m: d.hill_elev_max_m,
            hill_relief_max_m: d.hill_relief_max_m,
            basin_min_ha: d.basin_min_ha,
            basin_min_width_m: d.basin_min_width_m,
            basin_slope_guard_deg: d.basin_slope_guard_deg,
            basin_rim_rise_m: d.basin_rim_rise_m,
            wide_valley_min_width_m: d.wide_valley_min_width_m,
            write_diagnostics: d.write_diagnostics,
        }
    }

    fn to_core(&self) -> topo_core::pipeline::Params {
        let d = topo_core::pipeline::Params::default();
        topo_core::pipeline::Params {
            dem_path: self.dem_path.clone(),
            out_dir: self.out_dir.clone(),
            hill_elev_max_m: self.hill_elev_max_m,
            hill_relief_max_m: self.hill_relief_max_m,
            basin_min_ha: self.basin_min_ha,
            basin_min_width_m: self.basin_min_width_m,
            basin_slope_guard_deg: self.basin_slope_guard_deg,
            basin_floor_slope_deg: d.basin_floor_slope_deg,
            basin_rim_rise_m: self.basin_rim_rise_m,
            basin_max_inner_relief_m: d.basin_max_inner_relief_m,
            wide_valley_min_width_m: self.wide_valley_min_width_m,
            write_diagnostics: self.write_diagnostics,
        }
    }
}

enum WorkerMsg {
    Progress(String, f32, String),
    Done(String, Vec<(u8, f64)>),
    Failed(String),
    DemPreview(u64, Vec<u8>, Vec<u8>, usize, usize),
}

#[derive(Clone, Copy, PartialEq)]
enum Layer {
    Dem,
    DemShade,
    Terrain,
    Subclass,
    Confidence,
    HRel,
    ZMacro,
    RelMacro,
    Tpi300,
    Tpi1800,
    SlopeSmooth,
    BasinMask,
}

#[derive(Clone, Copy, PartialEq)]
enum Page {
    Workbench,
    ParamDocs,
}

struct StatRow {
    name: &'static str,
    color: egui::Color32,
    area_km2: f64,
}

// ============================== 主题/字体 ==============================
fn apply_theme(ctx: &egui::Context) {
    let mut st = egui::Style::default();
    let v = &mut st.visuals;
    v.dark_mode = false;
    v.panel_fill = theme::BG_PANEL;
    v.extreme_bg_color = theme::BG_WIN;
    v.window_fill = theme::BG_CARD;
    v.widgets.noninteractive.bg_fill = theme::BG_CARD;
    v.widgets.noninteractive.fg_stroke = egui::Stroke::new(1.0, theme::TEXT_SUB);
    v.widgets.noninteractive.bg_stroke = egui::Stroke::new(1.0, theme::STROKE);
    v.widgets.inactive.bg_fill = theme::BG_INPUT;
    v.widgets.inactive.fg_stroke = egui::Stroke::new(1.0, theme::TEXT);
    v.widgets.inactive.bg_stroke = egui::Stroke::new(1.0, theme::STROKE);
    v.widgets.hovered.bg_fill = theme::BG_HOVER;
    v.widgets.hovered.fg_stroke = egui::Stroke::new(1.2, theme::ACCENT);
    v.widgets.hovered.bg_stroke = egui::Stroke::new(1.0, theme::ACCENT);
    v.widgets.active.bg_fill = theme::BG_HOVER;
    v.widgets.active.fg_stroke = egui::Stroke::new(1.0, theme::ACCENT_DIM);
    v.selection.stroke = egui::Stroke::new(1.6, theme::ACCENT);
    v.selection.bg_fill = theme::ACCENT.gamma_multiply(0.14);
    st.spacing.item_spacing = egui::vec2(8.0, 7.0);
    st.spacing.button_padding = egui::vec2(10.0, 5.0);
    st.text_styles = [
        (egui::TextStyle::Heading, egui::FontId::proportional(20.0)),
        (egui::TextStyle::Body, egui::FontId::proportional(13.5)),
        (egui::TextStyle::Small, egui::FontId::proportional(11.0)),
        (egui::TextStyle::Button, egui::FontId::proportional(13.5)),
        (egui::TextStyle::Monospace, egui::FontId::monospace(12.0)),
    ]
    .into();
    ctx.set_style(st);
    setup_chinese_fonts(ctx);
}

fn setup_chinese_fonts(ctx: &egui::Context) {
    let candidates = [
        r"C:\Windows\Fonts\msyh.ttc",
        r"C:\Windows\Fonts\simhei.ttf",
        r"C:\Windows\Fonts\Deng.ttf",
        r"C:\Windows\Fonts\simsun.ttc",
    ];
    let mut fonts = egui::FontDefinitions::default();
    for path in candidates {
        if let Ok(bytes) = std::fs::read(path) {
            fonts
                .font_data
                .insert("cjk".to_owned(), std::sync::Arc::new(egui::FontData::from_owned(bytes)));
            for fam in [egui::FontFamily::Proportional, egui::FontFamily::Monospace] {
                fonts.families.entry(fam).or_default().insert(0, "cjk".to_owned());
            }
            ctx.set_fonts(fonts);
            eprintln!("已加载中文字体: {path}");
            return;
        }
    }
    eprintln!("警告: 未找到系统中文字体, 界面中文将无法显示");
}

// ============================== 通用组件 ==============================
fn card<R>(
    ui: &mut egui::Ui,
    accent: egui::Color32,
    badge: &str,
    title: &str,
    body: impl FnOnce(&mut egui::Ui) -> R,
) -> R {
    egui::Frame::new()
        .fill(theme::BG_CARD)
        .stroke(egui::Stroke::new(1.0, theme::STROKE))
        .corner_radius(8.0)
        .inner_margin(egui::Margin::same(10))
        .outer_margin(egui::Margin { left: 4, right: 0, top: 0, bottom: 0 })
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                let (r, _) = ui.allocate_exact_size(egui::vec2(3.5, 16.0), egui::Sense::hover());
                ui.painter().rect_filled(r, 2.0, accent);
                ui.label(egui::RichText::new(badge).monospace().color(accent).strong());
                ui.label(egui::RichText::new(title).strong());
            });
            ui.add_space(2.0);
            body(ui)
        })
        .inner
}

fn row<R>(ui: &mut egui::Ui, label: &str, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    ui.horizontal(|ui| {
        ui.add_sized(
            [168.0, 18.0],
            egui::Label::new(egui::RichText::new(label).color(theme::TEXT_SUB)),
        );
        add(ui)
    })
    .inner
}

fn num(ui: &mut egui::Ui, label: &str, v: &mut f64, speed: f64) {
    row(ui, label, |ui| {
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            ui.set_min_width(ui.available_width());
            ui.add_sized(
                [ui.available_width(), 20.0],
                egui::DragValue::new(v).speed(speed).max_decimals(2),
            )
        });
    });
}

fn load_gray_texture(ctx: &egui::Context, name: &str, path: &std::path::Path) -> Option<egui::TextureHandle> {
    let (data, w, h) = topogray(path, 1400)?;
    Some(ctx.load_texture(
        name,
        egui::ColorImage::from_rgba_unmultiplied([w, h], &data),
        egui::TextureOptions::LINEAR,
    ))
}

fn topogray(path: &std::path::Path, max_w: usize) -> Option<(Vec<u8>, usize, usize)> {
    let (data, meta) = topo_core::geotiff::read_f32(path).ok()?;
    let w = meta.width as usize;
    let h = meta.height as usize;
    let mut srt: Vec<f32> = data.iter().copied().filter(|v| v.is_finite()).collect();
    if srt.is_empty() {
        return None;
    }
    srt.sort_by(|a, b| a.total_cmp(b));
    let lo = srt[srt.len() / 20];
    let hi = srt[srt.len() * 19 / 20];
    let span = (hi - lo).max(1e-6);
    let step = (w / max_w).max(1);
    let nw = (w / step).max(1);
    let nh = (h / step).max(1);
    let mut out = vec![0u8; nw * nh * 4];
    for y in 0..nh {
        for x in 0..nw {
            let v = data[(y * step).min(h - 1) * w + (x * step).min(w - 1)];
            let g = if v.is_finite() {
                ((v - lo) / span * 255.0).clamp(0.0, 255.0) as u8
            } else {
                0
            };
            let o = (y * nw + x) * 4;
            out[o] = g;
            out[o + 1] = g;
            out[o + 2] = g;
            out[o + 3] = 255;
        }
    }
    Some((out, nw, nh))
}

fn load_u8_cmap_texture(
    ctx: &egui::Context,
    name: &str,
    path: &std::path::Path,
) -> Option<egui::TextureHandle> {
    let (data, w, h) = topo_core::geotiff::read_u8_preview(path, 1600).ok()?;
    let rgba = colorize(&data);
    Some(ctx.load_texture(
        name,
        egui::ColorImage::from_rgba_unmultiplied([w, h], &rgba),
        egui::TextureOptions::LINEAR,
    ))
}

fn status_pill(ui: &mut egui::Ui, running: bool, stage: &str, pct: f32) {
    let (color, text) = if running {
        (theme::WARN, format!("⟳ {stage} {pct:.0}%"))
    } else if !stage.is_empty() {
        (theme::OK, "✓ 就绪".to_string())
    } else {
        (theme::TEXT_DIM, "待机".to_string())
    };
    egui::Frame::new()
        .fill(color.gamma_multiply(0.16))
        .stroke(egui::Stroke::new(1.0, color.gamma_multiply(0.55)))
        .corner_radius(10.0)
        .inner_margin(egui::Margin::symmetric(10, 4))
        .show(ui, |ui| {
            ui.label(egui::RichText::new(text).color(color).small().strong());
        });
}

fn primary_button(ui: &mut egui::Ui, text: &str, enabled: bool) -> bool {
    let size = egui::vec2(ui.available_width(), 34.0);
    ui.add_enabled(
        enabled,
        egui::Button::new(egui::RichText::new(text).strong().size(14.5).color(egui::Color32::WHITE))
            .fill(if enabled { theme::ACCENT_DIM } else { theme::TEXT_DIM })
            .corner_radius(8.0)
            .min_size(size),
    )
    .clicked()
}

fn ghost_button(ui: &mut egui::Ui, text: &str) -> bool {
    ui.add_sized(
        [ui.available_width(), 26.0],
        egui::Button::new(egui::RichText::new(text).color(theme::TEXT_SUB))
            .fill(egui::Color32::TRANSPARENT)
            .stroke(egui::Stroke::new(1.0, theme::STROKE))
            .corner_radius(6.0),
    )
    .clicked()
}

fn chip(ui: &mut egui::Ui, text: &str, selected: bool) -> bool {
    let (fill, stroke, txt) = if selected {
        (
            theme::ACCENT.gamma_multiply(0.25),
            egui::Stroke::new(1.2, theme::ACCENT),
            egui::RichText::new(text).color(theme::ACCENT).strong(),
        )
    } else {
        (
            theme::BG_CARD,
            egui::Stroke::new(1.0, theme::STROKE),
            egui::RichText::new(text).color(theme::TEXT_SUB),
        )
    };
    ui.add(egui::Button::new(txt).fill(fill).stroke(stroke).corner_radius(12.0))
        .clicked()
}

// ============================== App ==============================
struct App {
    params: Params,
    page: Page,
    running: bool,
    request_start: bool,
    cancel: Arc<std::sync::atomic::AtomicBool>,
    worker: Option<JoinHandle<()>>,
    rx: Option<Receiver<WorkerMsg>>,
    log: Vec<(String, bool)>,
    last_stage: String,
    last_pct: f32,
    result_summary: Option<String>,
    stats: Vec<StatRow>,
    tex_terrain: Option<egui::TextureHandle>,
    tex_sub: Option<egui::TextureHandle>,
    tex_extra: [Option<egui::TextureHandle>; 8],
    tex_dem: Option<egui::TextureHandle>,
    tex_dem_shade: Option<egui::TextureHandle>,
    dem_rx: Option<Receiver<WorkerMsg>>,
    dem_gen: u64,
    dem_loading: bool,
    layer: Layer,
    view_scale: f32,
    view_ox: f32,
    view_oy: f32,
    data_wh: (f32, f32),
}

impl App {
    fn new(cc: &eframe::CreationContext<'_>) -> Self {
        apply_theme(&cc.egui_ctx);
        let mut app = App {
            params: Params::defaults(),
            page: Page::Workbench,
            running: false,
            request_start: false,
            cancel: Arc::new(std::sync::atomic::AtomicBool::new(false)),
            worker: None,
            rx: None,
            log: Vec::new(),
            last_stage: String::new(),
            last_pct: 0.0,
            result_summary: None,
            stats: Vec::new(),
            tex_terrain: None,
            tex_sub: None,
            tex_extra: [None, None, None, None, None, None, None, None],
            tex_dem: None,
            tex_dem_shade: None,
            dem_rx: None,
            dem_gen: 0,
            dem_loading: false,
            layer: Layer::Terrain,
            view_scale: 0.12,
            view_ox: 0.0,
            view_oy: 0.0,
            data_wh: (1000.0, 1000.0),
        };
        if std::env::var("TOPOSUITE_PAGE").as_deref() == Ok("docs") {
            app.page = Page::ParamDocs;
        }
        if let Ok(dp) = std::env::var("TOPOSUITE_DEMPATH") {
            app.params.dem_path = dp;
            if let Ok(od) = std::env::var("TOPOSUITE_OUT") {
                app.params.out_dir = od;
            }
        }
        if let Ok(demo) = std::env::var("TOPOSUITE_DEMO") {
            app.params.dem_path = demo;
            app.params.out_dir = std::env::var("TOPOSUITE_OUT").unwrap_or_else(|_| "demo_out".into());
            app.request_start = true;
        }
        app
    }

    fn spawn_dem_preview(&mut self, path: String, ctx: &egui::Context) {
        self.dem_gen += 1;
        self.dem_loading = true;
        self.tex_dem = None;
        let gen = self.dem_gen;
        let (tx, rx): (Sender<WorkerMsg>, Receiver<WorkerMsg>) = channel();
        self.dem_rx = Some(rx);
        let ctx2 = ctx.clone();
        std::thread::spawn(move || {
            let res = (|| -> Result<(Vec<u8>, Vec<u8>, usize, usize), String> {
                let (dem, meta) = topo_core::geotiff::read_f32(&path).map_err(|e| e.to_string())?;
                let (w, h) = (meta.width as usize, meta.height as usize);
                let res_m = meta.resolution();
                let (small, sw, sh) = if w > 1600 {
                    let dst = res_m * (w as f64 / 1600.0);
                    topo_core::terrain::box_downsample(&dem, w, h, res_m, dst)
                } else {
                    (dem, w, h)
                };
                let hypso = topo_core::terrain::hypsometric_rgba(&small, sw, sh);
                let shade = topo_core::terrain::hillshade_rgba(&small, sw, sh, res_m);
                Ok((hypso, shade, sw, sh))
            })();
            match res {
                Ok((hypso, shade, w, h)) => {
                    let _ = tx.send(WorkerMsg::DemPreview(gen, hypso, shade, w, h));
                }
                Err(e) => {
                    let _ = tx.send(WorkerMsg::Failed(e));
                }
            }
            ctx2.request_repaint();
        });
    }

    fn poll_dem(&mut self, ctx: &egui::Context) {
        if let Some(rx) = &self.dem_rx {
            while let Ok(msg) = rx.try_recv() {
                match msg {
                    WorkerMsg::DemPreview(gen, hypso, shade, w, h) if gen == self.dem_gen => {
                        self.tex_dem = Some(ctx.load_texture(
                            "tex_dem",
                            egui::ColorImage::from_rgba_unmultiplied([w, h], &hypso),
                            egui::TextureOptions::LINEAR,
                        ));
                        self.tex_dem_shade = Some(ctx.load_texture(
                            "tex_dem_shade",
                            egui::ColorImage::from_rgba_unmultiplied([w, h], &shade),
                            egui::TextureOptions::LINEAR,
                        ));
                        self.data_wh = (w as f32, h as f32);
                        self.dem_loading = false;
                        self.layer = Layer::Dem;
                        self.view_scale = ((1180.0 / w as f32).min(600.0 / h as f32)).max(0.02);
                        self.view_ox = 0.0;
                        self.view_oy = 0.0;
                        self.log.push(("✓ DEM 预览已加载".into(), false));
                    }
                    WorkerMsg::Failed(e) if self.dem_loading => {
                        self.dem_loading = false;
                        self.log.push((format!("✗ DEM 预览失败: {e}"), true));
                    }
                    _ => {}
                }
            }
        }
    }

    fn start_run(&mut self, ctx: &egui::Context) {
        let params = self.params.to_core();
        self.running = true;
        self.cancel
            .store(false, std::sync::atomic::Ordering::Relaxed);
        self.log.clear();
        self.result_summary = None;
        self.stats.clear();
        self.tex_extra = [None, None, None, None, None, None, None, None];
        let (tx, rx): (Sender<WorkerMsg>, Receiver<WorkerMsg>) = channel();
        self.rx = Some(rx);
        let cancel = Arc::clone(&self.cancel);
        let ctx2 = ctx.clone();
        self.worker = Some(std::thread::spawn(move || {
            let res = topo_core::pipeline::run(
                &params,
                &|p| {
                    let _ = tx.send(WorkerMsg::Progress(p.stage.clone(), p.pct, p.msg.clone()));
                    !cancel.load(std::sync::atomic::Ordering::Relaxed)
                },
                &cancel,
            );
            match res {
                Ok(out) => {
                    let _ = tx.send(WorkerMsg::Done(out.report, out.stats));
                }
                Err(topo_core::error::CoreError::Cancelled) => {
                    let _ = tx.send(WorkerMsg::Failed("已取消".into()));
                }
                Err(e) => {
                    let _ = tx.send(WorkerMsg::Failed(format!("{e}")));
                }
            }
            ctx2.request_repaint();
        }));
    }

    fn poll_worker(&mut self, ctx: &egui::Context) {
        if let Some(rx) = &self.rx {
            while let Ok(msg) = rx.try_recv() {
                match msg {
                    WorkerMsg::Progress(stage, pct, m) => {
                        self.last_stage = stage;
                        self.last_pct = pct;
                        self.log.push((format!("[{pct:5.1}%] {m}"), false));
                        if self.log.len() > 500 {
                            self.log.remove(0);
                        }
                    }
                    WorkerMsg::DemPreview(..) => {}
                    WorkerMsg::Done(report, stats) => {
                        self.result_summary = Some(report);
                        self.log.push(("✓ Proto-B v2.1 划分完成, 成果已写入输出目录".into(), false));
                        let base = std::path::Path::new(&self.params.out_dir);
                        if let Ok((data, w, h)) = topo_core::geotiff::read_u8_preview(
                            base.join("terrain_position.tif"),
                            2400,
                        ) {
                            let rgba = colorize(&data);
                            self.tex_terrain = Some(ctx.load_texture(
                                "tex_terrain",
                                egui::ColorImage::from_rgba_unmultiplied([w, h], &rgba),
                                egui::TextureOptions::LINEAR,
                            ));
                            self.data_wh = (w as f32, h as f32);
                            self.stats = theme::CLASS_COLORS
                                .iter()
                                .filter_map(|(code, name, col)| {
                                    stats.iter().find(|(c, _)| c == code).map(|(_, a)| StatRow {
                                        name,
                                        color: *col,
                                        area_km2: *a,
                                    })
                                })
                                .collect();
                            self.layer = Layer::Terrain;
                            self.view_scale = ((1180.0 / w as f32).min(600.0 / h as f32)).max(0.02);
                            self.view_ox = 0.0;
                            self.view_oy = 0.0;
                        }
                        if let Ok((data, w, h)) = topo_core::geotiff::read_u8_preview(
                            base.join("geomorph_subclass.tif"),
                            2400,
                        ) {
                            let rgba = colorize_sub(&data);
                            self.tex_sub = Some(ctx.load_texture(
                                "tex_sub",
                                egui::ColorImage::from_rgba_unmultiplied([w, h], &rgba),
                                egui::TextureOptions::LINEAR,
                            ));
                        }
                        self.running = false;
                    }
                    WorkerMsg::Failed(e) => {
                        self.log.push((format!("✗ 失败: {e}"), true));
                        self.running = false;
                    }
                }
            }
        }
    }

    fn params_panel(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            let w = (ui.available_width() - 8.0) / 2.0;
            let nav = |ui: &mut egui::Ui, text: &str, sel: bool| {
                ui.add_sized(
                    [w, 30.0],
                    egui::Button::new(egui::RichText::new(text).strong())
                        .fill(if sel { theme::ACCENT.gamma_multiply(0.16) } else { theme::BG_CARD })
                        .stroke(egui::Stroke::new(
                            1.0,
                            if sel { theme::ACCENT } else { theme::STROKE },
                        ))
                        .corner_radius(8.0),
                )
                .clicked()
            };
            if nav(ui, "⚙  划分", self.page == Page::Workbench) {
                self.page = Page::Workbench;
            }
            if nav(ui, "📖  参数详解", self.page == Page::ParamDocs) {
                self.page = Page::ParamDocs;
            }
        });
        ui.add_space(6.0);
        match self.page {
            Page::Workbench => self.workbench_panel(ui),
            Page::ParamDocs => self.docs_panel(ui),
        }
    }

    fn docs_panel(&mut self, ui: &mut egui::Ui) {
        egui::ScrollArea::vertical().show(ui, |ui| {
            ui.label(
                egui::RichText::new(
                    "TerraPos v0.2.0 采用西南区耕地质量评价官方 Proto-B v2.1 引擎（与新增耕地辅助工具 1:1 数值对齐）：精确输出 8 类地形部位（含山间盆地 1、宽谷盆地 2、丘陵下/中/上 3/4/5、山地坡下/中/上 6/7/8）。拿不准时请保持默认值。",
                )
                .color(theme::TEXT_SUB)
                .small(),
            );
            ui.add_space(8.0);
            for (group, accent, items) in PARAM_DOCS {
                egui::Frame::new()
                    .fill(theme::BG_CARD)
                    .stroke(egui::Stroke::new(1.0, theme::STROKE))
                    .corner_radius(8.0)
                    .inner_margin(egui::Margin::same(10))
                    .outer_margin(egui::Margin { bottom: 8, ..Default::default() })
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            let (r, _) = ui.allocate_exact_size(egui::vec2(3.5, 16.0), egui::Sense::hover());
                            ui.painter().rect_filled(r, 2.0, *accent);
                            ui.label(egui::RichText::new(*group).strong().color(*accent));
                        });
                        ui.add_space(4.0);
                        for item in items.iter() {
                            egui::CollapsingHeader::new(
                                egui::RichText::new(item.name).strong().size(13.0),
                            )
                            .id_salt((*group, item.name))
                            .default_open(true)
                            .show(ui, |ui| {
                                ui.horizontal(|ui| {
                                    ui.label(egui::RichText::new("默认").small().color(theme::TEXT_DIM));
                                    ui.label(
                                        egui::RichText::new(item.default)
                                            .monospace()
                                            .small()
                                            .color(theme::ACCENT_DIM),
                                    );
                                });
                                ui.label(egui::RichText::new(item.what).small());
                                ui.label(egui::RichText::new(item.effect).small().color(theme::TEXT_SUB));
                                ui.add_space(2.0);
                            });
                        }
                    });
            }
        });
    }

    fn workbench_panel(&mut self, ui: &mut egui::Ui) {
        let can_run =
            !self.params.dem_path.is_empty() && !self.params.out_dir.is_empty() && !self.dem_loading;

        card(ui, theme::SEC[0], "01", "数据导入", |ui| {
            if ui
                .add_sized([ui.available_width(), 30.0], egui::Button::new("🗂  选择 DEM GeoTIFF..."))
                .clicked()
            {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter("GeoTIFF", &["tif", "tiff"])
                    .pick_file()
                {
                    self.params.dem_path = p.display().to_string();
                    if self.params.out_dir.is_empty() {
                        let base = std::env::current_exe()
                            .ok()
                            .and_then(|e| e.parent().map(|d| d.to_path_buf()))
                            .or_else(|| p.parent().map(|d| d.to_path_buf()))
                            .unwrap_or_else(|| std::path::PathBuf::from("."));
                        self.params.out_dir = base.join("topo_out").display().to_string();
                    }
                    self.spawn_dem_preview(self.params.dem_path.clone(), ui.ctx());
                }
            }
            ui.label(
                egui::RichText::new(if self.params.dem_path.is_empty() {
                    "未选择 — 支持 float32 投影米制 GeoTIFF".to_string()
                } else {
                    self.params
                        .dem_path
                        .rsplit(['\\', '/'])
                        .next()
                        .unwrap_or("")
                        .to_string()
                })
                .small()
                .color(if self.params.dem_path.is_empty() {
                    theme::TEXT_DIM
                } else {
                    theme::OK
                }),
            );
            ui.add_space(2.0);
            ui.horizontal(|ui| {
                ui.label(egui::RichText::new("输出:").small().color(theme::TEXT_DIM));
                ui.label(
                    egui::RichText::new(if self.params.out_dir.is_empty() {
                        "(随 DEM 自动设定)".to_string()
                    } else {
                        self.params.out_dir.clone()
                    })
                    .small()
                    .color(theme::TEXT_DIM),
                );
                if ui.small_button("更改").clicked() {
                    if let Some(p) = rfd::FileDialog::new().pick_folder() {
                        self.params.out_dir = p.display().to_string();
                    }
                }
            });
        });
        ui.add_space(8.0);

        card(ui, theme::SEC[1], "02", "Proto-B v2.1 宏观与盆地参数", |ui| {
            ui.label(
                egui::RichText::new("两级物理解耦：500m 丘山分界 + 盆地强判据 + 窄臂剪除 + HC-05")
                    .small()
                    .color(theme::TEXT_DIM),
            );
            num(ui, "丘山海拔分界 (m)", &mut self.params.hill_elev_max_m, 10.0);
            num(ui, "深谷起伏上限 (m)", &mut self.params.hill_relief_max_m, 10.0);
            num(ui, "盆地最小面积 (ha)", &mut self.params.basin_min_ha, 0.5);
            ui.label(
                egui::RichText::new(format!("   ≈ {:.1} 亩（默认 33.3 ha ≈ 500 亩）", self.params.basin_min_ha * 15.0))
                    .small()
                    .color(theme::TEXT_DIM),
            );
            num(ui, "盆地最小全宽 (m)", &mut self.params.basin_min_width_m, 5.0);
            num(ui, "盆地围限抬升 (m)", &mut self.params.basin_rim_rise_m, 1.0);
            num(ui, "宽谷最小谷底宽 (m)", &mut self.params.wide_valley_min_width_m, 10.0);
            num(ui, "盆地核心坡度守卫 (°)", &mut self.params.basin_slope_guard_deg, 0.5);
            ui.checkbox(&mut self.params.write_diagnostics, "输出物理场诊断层 (diagnostics/)");
        });
        ui.add_space(8.0);

        card(ui, theme::SEC[2], "03", "标准 8 类编码体系", |ui| {
            for (_, name, col) in theme::CLASS_COLORS {
                ui.horizontal(|ui| {
                    let (r, _) = ui.allocate_exact_size(egui::vec2(10.0, 10.0), egui::Sense::hover());
                    ui.painter().rect_filled(r, 2.0, col);
                    ui.label(egui::RichText::new(name).small());
                });
            }
        });
        ui.add_space(10.0);

        if primary_button(
            ui,
            if self.running { "计算中…" } else { "▶  运行划分" },
            can_run && !self.running,
        ) {
            self.request_start = true;
        }
        ui.add_space(6.0);
        if ghost_button(ui, "恢复默认参数") {
            let d = Params::defaults();
            self.params.hill_elev_max_m = d.hill_elev_max_m;
            self.params.hill_relief_max_m = d.hill_relief_max_m;
            self.params.basin_min_ha = d.basin_min_ha;
            self.params.basin_min_width_m = d.basin_min_width_m;
            self.params.basin_slope_guard_deg = d.basin_slope_guard_deg;
            self.params.basin_rim_rise_m = d.basin_rim_rise_m;
            self.params.wide_valley_min_width_m = d.wide_valley_min_width_m;
            self.params.write_diagnostics = d.write_diagnostics;
        }
        ui.add_space(4.0);
    }

    fn preview_panel(&mut self, ui: &mut egui::Ui) {
        let has_result = self.tex_terrain.is_some();
        ui.add_space(6.0);
        ui.horizontal_wrapped(|ui| {
            ui.add_space(8.0);
            if self.tex_dem.is_some() || self.dem_loading {
                ui.label(egui::RichText::new("预览").strong());
                ui.separator();
                if chip(ui, "DEM 高程", self.layer == Layer::Dem) {
                    self.layer = Layer::Dem;
                }
                if self.tex_dem_shade.is_some() && chip(ui, "DEM 阴影", self.layer == Layer::DemShade) {
                    self.layer = Layer::DemShade;
                }
            }
            if has_result {
                if self.tex_dem.is_some() {
                    ui.separator();
                } else {
                    ui.label(egui::RichText::new("结果预览").strong());
                    ui.separator();
                }
                if chip(ui, "地形部位(8类)", self.layer == Layer::Terrain) {
                    self.layer = Layer::Terrain;
                }
                if chip(ui, "地貌亚类", self.layer == Layer::Subclass) {
                    self.layer = Layer::Subclass;
                }
                let extra_layers: [(Layer, &str, &str, usize, bool); 8] = [
                    (Layer::Confidence, "置信度", "terrain_confidence.tif", 0, false),
                    (Layer::HRel, "相对坡位 h_rel", "diagnostics/h_rel.tif", 1, false),
                    (Layer::ZMacro, "宏观高程 z_macro", "diagnostics/z_macro.tif", 2, false),
                    (Layer::RelMacro, "1km 起伏", "diagnostics/rel_macro.tif", 3, false),
                    (Layer::Tpi300, "TPI 300m", "diagnostics/tpi300.tif", 4, false),
                    (Layer::Tpi1800, "TPI 1800m", "diagnostics/tpi1800.tif", 5, false),
                    (Layer::SlopeSmooth, "平滑坡度", "diagnostics/slope_smooth.tif", 6, false),
                    (Layer::BasinMask, "盆地掩膜", "diagnostics/basin_mask.tif", 7, true),
                ];
                for (lk, label, rel, slot, is_u8_cmap) in extra_layers {
                    if chip(ui, label, self.layer == lk) {
                        let path = std::path::Path::new(&self.params.out_dir).join(rel);
                        if self.tex_extra[slot].is_none() {
                            self.tex_extra[slot] = if is_u8_cmap {
                                load_u8_cmap_texture(ui.ctx(), label, &path)
                            } else {
                                load_gray_texture(ui.ctx(), label, &path)
                            };
                        }
                        if self.tex_extra[slot].is_some() {
                            self.layer = lk;
                        }
                    }
                }
                ui.separator();
                if ui.small_button("−").clicked() {
                    self.view_scale = (self.view_scale / 1.25).max(0.008);
                }
                ui.monospace(format!("{:.1}x", self.view_scale / 0.12));
                if ui.small_button("+").clicked() {
                    self.view_scale = (self.view_scale * 1.25).min(1.0);
                }
                if ui.small_button("复位").clicked() {
                    self.view_scale = 0.12;
                    self.view_ox = 0.0;
                    self.view_oy = 0.0;
                }
            }
        });
        ui.add_space(4.0);

        let (rect, resp) = ui.allocate_exact_size(ui.available_size(), egui::Sense::click_and_drag());
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, 0.0, theme::BG_WIN);

        let tex = match self.layer {
            Layer::Dem => &self.tex_dem,
            Layer::DemShade => &self.tex_dem_shade,
            Layer::Terrain => &self.tex_terrain,
            Layer::Subclass => &self.tex_sub,
            Layer::Confidence => &self.tex_extra[0],
            Layer::HRel => &self.tex_extra[1],
            Layer::ZMacro => &self.tex_extra[2],
            Layer::RelMacro => &self.tex_extra[3],
            Layer::Tpi300 => &self.tex_extra[4],
            Layer::Tpi1800 => &self.tex_extra[5],
            Layer::SlopeSmooth => &self.tex_extra[6],
            Layer::BasinMask => &self.tex_extra[7],
        };
        if let Some(tex) = tex {
            if resp.hovered() {
                let scroll = ui.input(|i| i.raw_scroll_delta.y);
                if scroll != 0.0 {
                    let f = if scroll > 0.0 { 1.2 } else { 1.0 / 1.2 };
                    let mouse = resp.hover_pos().unwrap() - rect.left_top();
                    let mx = (mouse.x - self.view_ox * self.view_scale) / self.view_scale;
                    let my = (mouse.y - self.view_oy * self.view_scale) / self.view_scale;
                    self.view_scale = (self.view_scale * f).clamp(0.008, 1.0);
                    self.view_ox = (mouse.x - mx * self.view_scale) / self.view_scale;
                    self.view_oy = (mouse.y - my * self.view_scale) / self.view_scale;
                }
            }
            if resp.dragged() {
                self.view_ox += resp.drag_delta().x / self.view_scale;
                self.view_oy += resp.drag_delta().y / self.view_scale;
            }
            let (tw, th) = self.data_wh;
            let draw_w = tw * self.view_scale;
            let draw_h = th * self.view_scale;
            let x0 = rect.left() + self.view_ox * self.view_scale;
            let y0 = rect.top() + self.view_oy * self.view_scale;
            painter.image(
                tex.id(),
                egui::Rect::from_min_size(egui::pos2(x0, y0), egui::vec2(draw_w, draw_h)),
                egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)),
                egui::Color32::WHITE,
            );

            let items: Vec<(&str, egui::Color32)> = match self.layer {
                Layer::Dem | Layer::DemShade => Vec::new(),
                Layer::Terrain | Layer::BasinMask => theme::CLASS_COLORS
                    .iter()
                    .map(|(_, n, c)| (*n, *c))
                    .collect(),
                Layer::Subclass => vec![
                    ("低丘", egui::Color32::from_rgb(180, 230, 150)),
                    ("高丘", egui::Color32::from_rgb(110, 195, 110)),
                    ("低山", egui::Color32::from_rgb(250, 225, 130)),
                    ("中山", egui::Color32::from_rgb(235, 170, 90)),
                    ("高山", egui::Color32::from_rgb(205, 110, 75)),
                    ("极高山", egui::Color32::from_rgb(150, 65, 60)),
                    ("盆地", egui::Color32::from_rgb(85, 185, 235)),
                ],
                _ => Vec::new(),
            };
            if !items.is_empty() {
                let lg_h = items.len() as f32 * 18.0 + 12.0;
                let lg_rect = egui::Rect::from_min_size(
                    egui::pos2(rect.left() + 10.0, rect.bottom() - lg_h - 10.0),
                    egui::vec2(126.0, lg_h),
                );
                painter.rect_filled(
                    lg_rect,
                    6.0,
                    egui::Color32::from_rgba_unmultiplied(255, 255, 255, 242),
                );
                painter.rect_stroke(
                    lg_rect,
                    6.0,
                    egui::Stroke::new(1.0, theme::STROKE),
                    egui::StrokeKind::Inside,
                );
                for (i, (name, col)) in items.iter().enumerate() {
                    let p = lg_rect.left_top() + egui::vec2(10.0, 9.0 + i as f32 * 18.0);
                    painter.rect_filled(egui::Rect::from_min_size(p, egui::vec2(12.0, 12.0)), 3.0, *col);
                    painter.text(
                        p + egui::vec2(18.0, 6.0),
                        egui::Align2::LEFT_CENTER,
                        *name,
                        egui::FontId::proportional(12.0),
                        theme::TEXT,
                    );
                }
            }
        } else if self.dem_loading {
            painter.text(
                rect.center(),
                egui::Align2::CENTER_CENTER,
                "正在读取 DEM 并生成山体阴影预览…",
                egui::FontId::proportional(15.0),
                theme::TEXT_SUB,
            );
        } else if self.running {
            let c = rect.center();
            let bar_rect =
                egui::Rect::from_center_size(c + egui::vec2(0.0, 40.0), egui::vec2(380.0, 10.0));
            painter.rect_filled(bar_rect, 5.0, egui::Color32::from_rgb(226, 232, 240));
            let fill = bar_rect.width() * (self.last_pct / 100.0).clamp(0.0, 1.0);
            if fill > 1.0 {
                painter.rect_filled(
                    egui::Rect::from_min_size(bar_rect.left_top(), egui::vec2(fill, 10.0)),
                    5.0,
                    theme::ACCENT,
                );
            }
            painter.text(
                c + egui::vec2(0.0, -46.0),
                egui::Align2::CENTER_CENTER,
                format!("{}%", self.last_pct as i32),
                egui::FontId::proportional(42.0),
                theme::ACCENT,
            );
            painter.text(
                c + egui::vec2(0.0, -4.0),
                egui::Align2::CENTER_CENTER,
                &self.last_stage,
                egui::FontId::proportional(16.0),
                theme::TEXT,
            );
            painter.text(
                c + egui::vec2(0.0, 76.0),
                egui::Align2::CENTER_CENTER,
                "可点击右上角取消",
                egui::FontId::proportional(12.0),
                theme::TEXT_DIM,
            );
        } else {
            let c = rect.center();
            let badge_c = c + egui::vec2(0.0, -110.0);
            painter.rect_filled(
                egui::Rect::from_center_size(badge_c, egui::vec2(72.0, 72.0)),
                16.0,
                theme::ACCENT.gamma_multiply(0.10),
            );
            let tri = [
                badge_c + egui::vec2(-20.0, 18.0),
                badge_c + egui::vec2(0.0, -16.0),
                badge_c + egui::vec2(18.0, 18.0),
            ];
            painter.add(egui::Shape::convex_polygon(
                tri.to_vec(),
                theme::ACCENT.gamma_multiply(0.85),
                egui::Stroke::NONE,
            ));
            painter.circle_filled(badge_c + egui::vec2(10.0, -20.0), 5.0, theme::WARN);
            painter.text(
                c + egui::vec2(0.0, -30.0),
                egui::Align2::CENTER_CENTER,
                "Proto-B v2.1 · 从 DEM 划分 8 类地形部位",
                egui::FontId::proportional(19.0),
                theme::TEXT,
            );
            let steps = [
                ("1", "导入 DEM", "float32 投影米制 GeoTIFF"),
                ("2", "核对参数", "默认对齐西南区官方口径"),
                ("3", "运行划分", "输出 8 类栅格 + 报告 + 诊断"),
            ];
            for (i, (n, t, s)) in steps.iter().enumerate() {
                let p = c + egui::vec2(-210.0 + i as f32 * 170.0, 40.0);
                painter.circle_filled(p + egui::vec2(0.0, -14.0), 11.0, theme::ACCENT);
                painter.text(
                    p + egui::vec2(0.0, -14.0),
                    egui::Align2::CENTER_CENTER,
                    *n,
                    egui::FontId::proportional(12.0),
                    egui::Color32::WHITE,
                );
                painter.text(
                    p + egui::vec2(0.0, 8.0),
                    egui::Align2::CENTER_CENTER,
                    *t,
                    egui::FontId::proportional(13.5),
                    theme::TEXT,
                );
                painter.text(
                    p + egui::vec2(0.0, 28.0),
                    egui::Align2::CENTER_CENTER,
                    *s,
                    egui::FontId::proportional(10.0),
                    theme::TEXT_DIM,
                );
            }
            painter.text(
                c + egui::vec2(0.0, 110.0),
                egui::Align2::CENTER_CENTER,
                "选择左侧 DEM GeoTIFF 后点击「运行划分」开始（亦支持 --cli 无头批处理）",
                egui::FontId::proportional(12.0),
                theme::TEXT_DIM,
            );
        }
    }

    fn stats_strip(&mut self, ui: &mut egui::Ui) {
        if self.stats.is_empty() {
            return;
        }
        ui.add_space(6.0);
        egui::Frame::new()
            .fill(theme::BG_CARD)
            .corner_radius(8.0)
            .inner_margin(egui::Margin::symmetric(10, 8))
            .show(ui, |ui| {
                let max_area = self
                    .stats
                    .iter()
                    .map(|s| s.area_km2)
                    .fold(0f64, f64::max)
                    .max(1e-9);
                ui.horizontal(|ui| {
                    let n = self.stats.len().max(1) as f32;
                    for s in &self.stats {
                        let w = ((ui.available_width() - 32.0) / n).max(80.0);
                        egui::Frame::new()
                            .inner_margin(egui::Margin::symmetric(4, 4))
                            .show(ui, |ui| {
                                ui.set_min_width(w - 10.0);
                                ui.horizontal(|ui| {
                                    ui.label(egui::RichText::new("■").color(s.color).small());
                                    ui.label(egui::RichText::new(s.name).small());
                                });
                                ui.label(
                                    egui::RichText::new(format!("{:.1} km²", s.area_km2))
                                        .monospace()
                                        .strong(),
                                );
                                let frac = (s.area_km2 / max_area).clamp(0.0, 1.0);
                                let (r, _) = ui.allocate_exact_size(
                                    egui::vec2((w - 22.0).max(40.0), 4.0),
                                    egui::Sense::hover(),
                                );
                                ui.painter().rect_filled(r, 2.0, theme::BG_WIN);
                                if frac > 0.0 {
                                    ui.painter().rect_filled(
                                        egui::Rect::from_min_size(
                                            r.left_top(),
                                            egui::vec2(r.width() * frac as f32, 4.0),
                                        ),
                                        2.0,
                                        s.color,
                                    );
                                }
                            });
                    }
                });
            });
        ui.add_space(2.0);
    }
}

impl eframe::App for App {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        ctx.request_repaint();
        self.poll_worker(ctx);
        self.poll_dem(ctx);

        egui::TopBottomPanel::top("top")
            .frame(
                egui::Frame::new()
                    .fill(theme::BG_PANEL)
                    .inner_margin(egui::Margin::symmetric(12, 8))
                    .stroke(egui::Stroke::new(1.0, theme::STROKE)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    let (r, _) = ui.allocate_exact_size(egui::vec2(30.0, 30.0), egui::Sense::hover());
                    ui.painter().rect_filled(r, 8.0, theme::ACCENT_DIM);
                    ui.painter().text(
                        r.center(),
                        egui::Align2::CENTER_CENTER,
                        "TP",
                        egui::FontId::proportional(15.0),
                        egui::Color32::WHITE,
                    );
                    ui.vertical(|ui| {
                        ui.set_min_width(240.0);
                        ui.label(egui::RichText::new("TerraPos").strong().size(17.0));
                        ui.label(
                            egui::RichText::new(format!(
                                "v{} · Proto-B v2.1 西南区 8 部位 · 构建 {}",
                                env!("CARGO_PKG_VERSION"),
                                env!("BUILD_STAMP")
                            ))
                            .small()
                            .color(theme::TEXT_SUB),
                        );
                    });
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        status_pill(ui, self.running, &self.last_stage, self.last_pct);
                        if self.running
                            && ui
                                .add(egui::Button::new("取消").fill(theme::BG_INPUT).corner_radius(6.0))
                                .clicked()
                        {
                            self.cancel.store(true, std::sync::atomic::Ordering::Relaxed);
                        }
                    });
                });
            });

        egui::SidePanel::left("params")
            .exact_width(356.0)
            .frame(
                egui::Frame::new()
                    .fill(theme::BG_PANEL)
                    .inner_margin(egui::Margin::symmetric(8, 8)),
            )
            .resizable(false)
            .show(ctx, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| {
                    self.params_panel(ui);
                });
            });

        egui::TopBottomPanel::bottom("log")
            .height_range(egui::Rangef::new(96.0, 200.0))
            .frame(
                egui::Frame::new()
                    .fill(theme::BG_PANEL)
                    .inner_margin(egui::Margin::symmetric(8, 6)),
            )
            .show(ctx, |ui| {
                if !self.running {
                    if let Some(s) = &self.result_summary {
                        egui::CollapsingHeader::new(egui::RichText::new("面积统计报告").small())
                            .default_open(true)
                            .show(ui, |ui| {
                                egui::ScrollArea::vertical().max_height(90.0).show(ui, |ui| {
                                    ui.monospace(s);
                                });
                            });
                    }
                }
                egui::ScrollArea::vertical().stick_to_bottom(true).show(ui, |ui| {
                    for (l, is_err) in &self.log {
                        ui.monospace(
                            egui::RichText::new(l).color(if *is_err { theme::ERR } else { theme::TEXT_SUB }),
                        );
                    }
                });
            });

        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(theme::BG_WIN).inner_margin(egui::Margin::same(6)))
            .show(ctx, |ui| {
                if !self.running {
                    self.stats_strip(ui);
                }
                self.preview_panel(ui);
            });

        if self.request_start {
            self.request_start = false;
            if !self.params.dem_path.is_empty() && !self.running {
                self.start_run(ctx);
            }
        }
    }
}

fn colorize(class: &[u8]) -> Vec<u8> {
    let mut v = Vec::with_capacity(class.len() * 4);
    for &c in class {
        let col = if (c as usize) < topo_core::proto_b_v2::COLORMAP_RGB.len() {
            topo_core::proto_b_v2::COLORMAP_RGB[c as usize]
        } else {
            [12, 13, 16]
        };
        v.extend_from_slice(&[col[0], col[1], col[2], 255]);
    }
    v
}

fn colorize_sub(class: &[u8]) -> Vec<u8> {
    let table = [
        (1u8, [180u8, 230, 150]),
        (2, [110, 195, 110]),
        (3, [250, 225, 130]),
        (4, [235, 170, 90]),
        (5, [205, 110, 75]),
        (6, [150, 65, 60]),
        (7, [85, 185, 235]),
    ];
    let mut v = Vec::with_capacity(class.len() * 4);
    for &c in class {
        let col = table
            .iter()
            .find(|(k, _)| *k == c)
            .map(|x| x.1)
            .unwrap_or([12, 13, 16]);
        v.extend_from_slice(&[col[0], col[1], col[2], 255]);
    }
    v
}

// ============================== 参数详解数据 ==============================
struct ParamDoc {
    name: &'static str,
    default: &'static str,
    what: &'static str,
    effect: &'static str,
}

const PARAM_DOCS: &[(&str, egui::Color32, &[ParamDoc])] = &[
    (
        "Level-1A · 丘山宏观分界",
        theme::SEC[0],
        &[
            ParamDoc {
                name: "丘山海拔分界 (hill_elev_max_m)",
                default: "500.0 m",
                what: "采用 60 m 粗层高斯平滑宏观高程 z_macro 划定西南区官方 500 m 丘山边界，显著抑制原始等高线微孤岛与锯齿。",
                effect: "z_macro < 500 m 且 1 km 起伏 <= 500 m 归丘陵（无盆地，低平阶地/坡麓归丘陵下部）；否则归山地。",
            },
            ParamDoc {
                name: "深谷起伏上限 (hill_relief_max_m)",
                default: "500.0 m",
                what: "在 60 m 粗层对 300 m 交替序列滤波 (ASF) 表面计算 1 km 稳健起伏度 rel_macro。",
                effect: "绝对高程 < 500 m 但 1 km 起伏 > 500 m 的深切峡谷自动归入山地大类，避免峡谷陡坡被错归丘陵。",
            },
        ],
    ),
    (
        "Level-1B · 对象级盆地提取",
        theme::SEC[1],
        &[
            ParamDoc {
                name: "盆地最小面积 (basin_min_ha)",
                default: "33.3 ha (≈500 亩)",
                what: "~30 m 分析层平缓低位非高台对象经 3×3 开运算切窄喉及 <2.0 ha 小孔填补后的最小保留面积，且窄臂剪除后残片须满足该门槛。",
                effect: "调大则仅保留大型坝子与宽谷盆地；调小可保留小型山间洼地，默认 33.3 ha 对齐贵州坝区口径。",
            },
            ParamDoc {
                name: "盆地最小全宽 (basin_min_width_m)",
                default: "150.0 m",
                what: "基于各向异性欧氏距离变换 (EDT) 的对象最大内切圆直径下限，同时用于已接受盆地的窄臂开运算半径 (W/2)。",
                effect: "剔除窄峡谷河床并剪除盆缘宽度不足的细长窄臂。",
            },
            ParamDoc {
                name: "围限抬升与双类盆地 (basin_rim_rise_m / wide_valley_min_width_m)",
                default: "50.0 m / 300.0 m",
                what: "去趋势内部起伏 <=20 m、拟合平面倾角 <=3°；自适应外环 16 方位 P90 抬升 >=50 m。有效方位 >=10、抬升率 >=75%、PCA <=3.0 判 1 山间盆地；谷底宽 >=300 m、两翼各 >=50% 且总抬升 >=40% 判 2 宽谷盆地，否则自然回落山地斜坡。",
                effect: "彻底抑制弱围限缓坡与单侧 NoData 误判为盆地。",
            },
            ParamDoc {
                name: "盆地核心坡度守卫 (basin_slope_guard_deg)",
                default: "6.0°",
                what: "用于 Level-3 图斑核环精判核心 API，防止陡坎边缘地块误判入盆地。",
                effect: "坡度超过该阈值的盆缘图斑自动拦截并回落至 6 山地坡下。",
            },
        ],
    ),
    (
        "Level-2 & 护栏 · 坡位与正则化",
        theme::SEC[2],
        &[
            ParamDoc {
                name: "多尺度谷脊包络 h_rel",
                default: "180 / 480 / 960 m",
                what: "三尺度 min/max 包络融合得到连续相对坡位 h_rel ∈ [0, 1]，按三分位划分下/中/上。",
                effect: "丘陵域 (3/4/5) 与山地斜坡域 (6/7/8) 独立执行 5×5 整型众数平滑与 <0.81 ha 碎斑波前吸收，实现零跨界污染。",
            },
            ParamDoc {
                name: "HC-05 山顶缓台护栏",
                default: "h_rel>0.65 & slope<6° & TPI>+10m",
                what: "防止喀斯特孤峰或山顶缓台被补洞或平滑误判为盆地 (1/2) 或坡下 (3/6)。",
                effect: "自动恢复为上部 (5/8)；若紧邻坡下则提升至中部 (4/7)，避免新增上下直触边。",
            },
        ],
    ),
];

fn app_icon() -> Option<std::sync::Arc<egui::IconData>> {
    let png = include_bytes!("../assets/icon-256.png");
    let img = image::load_from_memory(png).ok()?.into_rgba8();
    let (w, h) = img.dimensions();
    Some(std::sync::Arc::new(egui::IconData {
        width: w,
        height: h,
        rgba: img.into_raw(),
    }))
}

fn install_panic_logger() {
    let exe = std::env::current_exe()
        .ok()
        .and_then(|p| p.parent().map(|d| d.join("TerraPos-错误日志.txt")))
        .unwrap_or_else(|| std::path::PathBuf::from("TerraPos-错误日志.txt"));
    std::panic::set_hook(Box::new(move |info| {
        use std::io::Write;
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_secs())
            .unwrap_or(0);
        if let Ok(mut f) = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&exe)
        {
            let _ = writeln!(f, "[unix {t}] panic: {info}");
        }
    }));
}

fn run_cli(args: &[String]) -> i32 {
    let mut params = topo_core::pipeline::Params::default();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--cli" => {}
            "--dem" if i + 1 < args.len() => {
                i += 1;
                params.dem_path = args[i].clone();
            }
            "--out" if i + 1 < args.len() => {
                i += 1;
                params.out_dir = args[i].clone();
            }
            "--no-diagnostics" => {
                params.write_diagnostics = false;
            }
            "--hill-elev" if i + 1 < args.len() => {
                i += 1;
                match args[i].parse::<f64>() {
                    Ok(v) => params.hill_elev_max_m = v,
                    Err(_) => {
                        eprintln!("无效 --hill-elev: {}", args[i]);
                        return 2;
                    }
                }
            }
            "--hill-relief" if i + 1 < args.len() => {
                i += 1;
                match args[i].parse::<f64>() {
                    Ok(v) => params.hill_relief_max_m = v,
                    Err(_) => {
                        eprintln!("无效 --hill-relief: {}", args[i]);
                        return 2;
                    }
                }
            }
            "--basin-min-ha" if i + 1 < args.len() => {
                i += 1;
                match args[i].parse::<f64>() {
                    Ok(v) => params.basin_min_ha = v,
                    Err(_) => {
                        eprintln!("无效 --basin-min-ha: {}", args[i]);
                        return 2;
                    }
                }
            }
            "--basin-min-width" if i + 1 < args.len() => {
                i += 1;
                match args[i].parse::<f64>() {
                    Ok(v) => params.basin_min_width_m = v,
                    Err(_) => {
                        eprintln!("无效 --basin-min-width: {}", args[i]);
                        return 2;
                    }
                }
            }
            "--slope-guard" if i + 1 < args.len() => {
                i += 1;
                match args[i].parse::<f64>() {
                    Ok(v) => params.basin_slope_guard_deg = v,
                    Err(_) => {
                        eprintln!("无效 --slope-guard: {}", args[i]);
                        return 2;
                    }
                }
            }
            "--rim-rise" if i + 1 < args.len() => {
                i += 1;
                match args[i].parse::<f64>() {
                    Ok(v) => params.basin_rim_rise_m = v,
                    Err(_) => {
                        eprintln!("无效 --rim-rise: {}", args[i]);
                        return 2;
                    }
                }
            }
            "--wide-valley-width" if i + 1 < args.len() => {
                i += 1;
                match args[i].parse::<f64>() {
                    Ok(v) => params.wide_valley_min_width_m = v,
                    Err(_) => {
                        eprintln!("无效 --wide-valley-width: {}", args[i]);
                        return 2;
                    }
                }
            }
            "--help" | "-h" => {
                println!(
                    "TerraPos v{} (Proto-B v2.1)\n用法: TerraPos.exe --cli --dem <in.tif> --out <out_dir> [--no-diagnostics] [--hill-elev 500] [--hill-relief 500] [--basin-min-ha 33.3] [--basin-min-width 150] [--rim-rise 50] [--wide-valley-width 300] [--slope-guard 6]",
                    env!("CARGO_PKG_VERSION")
                );
                return 0;
            }
            other => {
                eprintln!("未知参数: {other}");
                return 2;
            }
        }
        i += 1;
    }
    if params.dem_path.is_empty() || params.out_dir.is_empty() {
        eprintln!("CLI 模式需要同时提供 --dem <path> 与 --out <dir>");
        return 2;
    }
    let cancel = std::sync::atomic::AtomicBool::new(false);
    let t0 = std::time::Instant::now();
    match topo_core::pipeline::run(
        &params,
        &|p| {
            println!("[{:5.1}%] {} - {}", p.pct, p.stage, p.msg);
            true
        },
        &cancel,
    ) {
        Ok(out) => {
            println!(
                "DONE elapsed_s={:.4} valid_px={} patches={}",
                t0.elapsed().as_secs_f64(),
                out.raster_report.total_valid_px,
                out.raster_report.total_patches
            );
            0
        }
        Err(e) => {
            eprintln!("ERROR: {e}");
            1
        }
    }
}

fn main() -> eframe::Result {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--cli" || a == "--help" || a == "-h") {
        let code = run_cli(&args);
        std::process::exit(code);
    }
    install_panic_logger();
    let native = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1560.0, 940.0])
            .with_min_inner_size([1100.0, 700.0])
            .with_title(format!("TerraPos v{} 地形部位划分工具 (Proto-B v2.1)", env!("CARGO_PKG_VERSION")))
            .with_icon(app_icon().expect("app icon")),
        ..Default::default()
    };
    eframe::run_native(
        "TerraPos",
        native,
        Box::new(|cc| Ok(Box::new(App::new(cc)))),
    )
}

// ---------------- UI-to-core 映射测试 ----------------

#[cfg(test)]
mod ui_mapping_tests {
    use super::*;

    #[test]
    fn default_params_match_proto_b_v2() {
        let p = Params::defaults().to_core();
        assert!((p.hill_elev_max_m - 500.0).abs() < 1e-9);
        assert!((p.hill_relief_max_m - 500.0).abs() < 1e-9);
        assert!((p.basin_min_ha - 33.3).abs() < 1e-9);
        assert!((p.basin_min_width_m - 150.0).abs() < 1e-9);
        assert!((p.basin_slope_guard_deg - 6.0).abs() < 1e-9);
        assert!((p.basin_floor_slope_deg - 6.0).abs() < 1e-9);
        assert!((p.basin_rim_rise_m - 50.0).abs() < 1e-9);
        assert!((p.basin_max_inner_relief_m - 20.0).abs() < 1e-9);
        assert!((p.wide_valley_min_width_m - 300.0).abs() < 1e-9);
        assert!(p.write_diagnostics);
    }

    #[test]
    fn ui_class_colors_match_core_exact_8_classes() {
        assert_eq!(theme::CLASS_COLORS.len(), 8);
        for (i, (code, name, col)) in theme::CLASS_COLORS.iter().enumerate() {
            assert_eq!(*code, (i + 1) as u8);
            assert_eq!(*name, topo_core::proto_b_v2::CLASS_NAMES[i].1);
            let rgb = topo_core::proto_b_v2::COLORMAP_RGB[*code as usize];
            assert_eq!([col.r(), col.g(), col.b()], rgb);
        }
    }

    #[test]
    fn retired_controls_absent_from_state() {
        let json = serde_json::to_string(&Params::defaults().to_core()).unwrap();
        for retired in ["precision", "basin_tendency", "postprocess_strength", "stream_areas_km2", "SeedMode"] {
            assert!(!json.contains(retired), "状态中残留旧字段 {retired}");
        }
    }
}

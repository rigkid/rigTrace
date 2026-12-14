#include "TraceInternal.h"
#include "TraceSettings.h"

#include "CPaths.h"
#include "CWorkingRaster.h"
#include "PathFitOps.h"
#include "PathFlatten.h"
#include "Potrace.h"

#include <glm/glm.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

namespace rigkit {
namespace trace {
namespace {

struct IPt {
	int x = 0;
	int y = 0;
	bool operator==(const IPt& o) const { return x == o.x && y == o.y; }
};

struct IPtHash {
	size_t operator()(const IPt& p) const {
		return (static_cast<size_t>(p.x) * 73856093u) ^ (static_cast<size_t>(p.y) * 19349663u);
	}
};

bool polylineStraight(const std::vector<glm::vec2>& pts, float tol) {
	if (pts.size() < 2) {
		return false;
	}
	const glm::vec2 a = pts.front();
	const glm::vec2 b = pts.back();
	const glm::vec2 ab = b - a;
	const float ab2 = glm::dot(ab, ab) + 1e-8f;
	for (const auto& p : pts) {
		const float t = std::clamp(glm::dot(p - a, ab) / ab2, 0.f, 1.f);
		if (glm::length(p - (a + ab * t)) > tol) {
			return false;
		}
	}
	return true;
}

void finishStrokeCenterline(TraceShape& shape, std::vector<glm::vec2> center,
							const detail::Work& work, const TraceSettings& s, float widthPx) {
	detail::simplify(center, std::max(0.8f, s.simplifyTolerance));
	if (center.size() < 2) {
		return;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.stroked = 1;
	shape.evenOdd = 0;
	shape.strokeWidth = widthPx * scale;
	if (polylineStraight(center, std::max(1.2f, s.simplifyTolerance))) {
		shape.kind = ShapeKind::Line;
		shape.rectMin = work.toMm(center.front().x, center.front().y);
		shape.rectMax = work.toMm(center.back().x, center.back().y);
		shape.center = 0.5f * (shape.rectMin + shape.rectMax);
		shape.path = detail::linePathMm(shape.rectMin, shape.rectMax);
		return;
	}
	shape.kind = ShapeKind::Stroke;
	const bool closed = glm::length(center.front() - center.back()) < 2.5f;
	if (closed && center.size() >= 3) {
		std::vector<std::vector<glm::vec2>> rings;
		rings.push_back(detail::loopToMm(center, work));
		shape.path = pathEdit::fitRingsToPath(rings, std::max(0.35f, s.fitError));
		if (!shape.path.empty()) {
			return;
		}
	}
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, work.toMm(center[0].x, center[0].y), {}, {}});
	for (size_t i = 1; i < center.size(); ++i) {
		path.commands.push_back({Cmd::LineTo, work.toMm(center[i].x, center[i].y), {}, {}});
	}
	shape.path = std::move(path);
}

} // namespace

namespace detail {

std::vector<std::vector<glm::vec2>> marchingLoops(const std::vector<uint8_t>& fg, int w, int h) {
	std::unordered_map<IPt, IPt, IPtHash> next;
	auto isFg = [&](int x, int y) {
		return x >= 0 && y >= 0 && x < w && y < h && fg[static_cast<size_t>(y * w + x)] != 0;
	};
	for (int y = -1; y < h; ++y) {
		for (int x = -1; x < w; ++x) {
			const int bits = (isFg(x, y) ? 1 : 0) | (isFg(x + 1, y) ? 2 : 0) |
							 (isFg(x + 1, y + 1) ? 4 : 0) | (isFg(x, y + 1) ? 8 : 0);
			if (bits == 0 || bits == 15) {
				continue;
			}
			const IPt n{2 * x + 1, 2 * y};
			const IPt e{2 * x + 2, 2 * y + 1};
			const IPt s{2 * x + 1, 2 * y + 2};
			const IPt west{2 * x, 2 * y + 1};
			IPt a{}, b{};
			bool two = false;
			IPt a2{}, b2{};
			switch (bits) {
			case 1:
				a = west;
				b = n;
				break;
			case 2:
				a = n;
				b = e;
				break;
			case 3:
				a = west;
				b = e;
				break;
			case 4:
				a = e;
				b = s;
				break;
			case 5:
				a = west;
				b = n;
				two = true;
				a2 = e;
				b2 = s;
				break;
			case 6:
				a = n;
				b = s;
				break;
			case 7:
				a = west;
				b = s;
				break;
			case 8:
				a = s;
				b = west;
				break;
			case 9:
				a = s;
				b = n;
				break;
			case 10:
				a = n;
				b = e;
				two = true;
				a2 = s;
				b2 = west;
				break;
			case 11:
				a = s;
				b = e;
				break;
			case 12:
				a = e;
				b = west;
				break;
			case 13:
				a = e;
				b = n;
				break;
			case 14:
				a = n;
				b = west;
				break;
			default:
				continue;
			}
			next[a] = b;
			if (two) {
				next[a2] = b2;
			}
		}
	}

	std::vector<std::vector<glm::vec2>> loops;
	while (!next.empty()) {
		auto it = next.begin();
		const IPt start = it->first;
		std::vector<glm::vec2> loop;
		IPt cur = start;
		for (int guard = 0; guard < w * h * 4 && !next.empty(); ++guard) {
			auto f = next.find(cur);
			if (f == next.end()) {
				break;
			}
			loop.push_back({cur.x * 0.5f, cur.y * 0.5f});
			const IPt nxt = f->second;
			next.erase(f);
			cur = nxt;
			if (cur == start) {
				loop.push_back({start.x * 0.5f, start.y * 0.5f});
				break;
			}
		}
		if (loop.size() >= 4) {
			loops.push_back(std::move(loop));
		}
	}
	return loops;
}

float shoelace(const std::vector<glm::vec2>& pts) {
	if (pts.size() < 3) {
		return 0.f;
	}
	double acc = 0.0;
	for (size_t i = 0; i + 1 < pts.size(); ++i) {
		acc += static_cast<double>(pts[i].x) * pts[i + 1].y -
			   static_cast<double>(pts[i + 1].x) * pts[i].y;
	}
	return static_cast<float>(std::abs(acc) * 0.5);
}

float perimeter(const std::vector<glm::vec2>& pts) {
	float len = 0.f;
	for (size_t i = 1; i < pts.size(); ++i) {
		len += glm::length(pts[i] - pts[i - 1]);
	}
	return len;
}

void simplify(std::vector<glm::vec2>& pts, float tol) {
	if (pts.size() < 3 || tol <= 0.f) {
		return;
	}
	std::vector<uint8_t> keep(pts.size(), 0);
	keep.front() = 1;
	keep.back() = 1;
	std::vector<std::pair<size_t, size_t>> stack;
	stack.emplace_back(0, pts.size() - 1);
	while (!stack.empty()) {
		const auto [i0, i1] = stack.back();
		stack.pop_back();
		float maxD = 0.f;
		size_t mid = i0;
		const glm::vec2 a = pts[i0];
		const glm::vec2 b = pts[i1];
		const glm::vec2 ab = b - a;
		const float ab2 = glm::dot(ab, ab);
		for (size_t i = i0 + 1; i < i1; ++i) {
			float d = 0.f;
			if (ab2 < 1e-12f) {
				d = glm::length(pts[i] - a);
			} else {
				const float t = std::clamp(glm::dot(pts[i] - a, ab) / ab2, 0.f, 1.f);
				d = glm::length(pts[i] - (a + ab * t));
			}
			if (d > maxD) {
				maxD = d;
				mid = i;
			}
		}
		if (maxD > tol) {
			keep[mid] = 1;
			stack.emplace_back(i0, mid);
			stack.emplace_back(mid, i1);
		}
	}
	std::vector<glm::vec2> out;
	for (size_t i = 0; i < pts.size(); ++i) {
		if (keep[i]) {
			out.push_back(pts[i]);
		}
	}
	pts.swap(out);
}

bool loopInside(const std::vector<glm::vec2>& inner, const std::vector<glm::vec2>& outer) {
	if (inner.empty() || outer.size() < 3) {
		return false;
	}
	const glm::vec2 p = inner[inner.size() / 2];
	bool hit = false;
	for (size_t i = 0, j = outer.size() - 1; i < outer.size(); j = i++) {
		const glm::vec2& a = outer[j];
		const glm::vec2& b = outer[i];
		if (((a.y > p.y) != (b.y > p.y)) &&
			(p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y + 1e-8f) + a.x)) {
			hit = !hit;
		}
	}
	return hit;
}

bool pointInPoly(const glm::vec2& p, const std::vector<glm::vec2>& poly) {
	if (poly.size() < 3) {
		return false;
	}
	bool hit = false;
	for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) {
		const glm::vec2& a = poly[j];
		const glm::vec2& b = poly[i];
		if (((a.y > p.y) != (b.y > p.y)) &&
			(p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y + 1e-8f) + a.x)) {
			hit = !hit;
		}
	}
	return hit;
}

glm::vec2 contourCentroid(const std::vector<glm::vec2>& pts) {
	glm::vec2 c{0.f, 0.f};
	if (pts.empty()) {
		return c;
	}
	for (const auto& p : pts) {
		c += p;
	}
	return c / static_cast<float>(pts.size());
}

void appendPath(ecs::CPath& dst, const ecs::CPath& src) {
	dst.commands.insert(dst.commands.end(), src.commands.begin(), src.commands.end());
}

std::vector<ecs::CPath> splitSubpaths(const ecs::CPath& path) {
	std::vector<ecs::CPath> out;
	ecs::CPath cur;
	using Cmd = ecs::CPath::Cmd;
	for (const auto& cmd : path.commands) {
		if (cmd.type == Cmd::MoveTo && !cur.empty()) {
			out.push_back(std::move(cur));
			cur = {};
		}
		cur.commands.push_back(cmd);
	}
	if (!cur.empty()) {
		out.push_back(std::move(cur));
	}
	return out;
}

bool hatchy(const std::vector<uint8_t>& raw, int w, int h, int lab) {
	int flips = 0;
	int n = 0;
	for (int y = 1; y < h; ++y) {
		for (int x = 1; x < w; ++x) {
			const uint8_t v = raw[static_cast<size_t>(y * w + x)];
			if (v != static_cast<uint8_t>(lab)) {
				continue;
			}
			++n;
			if (raw[static_cast<size_t>(y * w + x - 1)] != v) {
				++flips;
			}
			if (raw[static_cast<size_t>((y - 1) * w + x)] != v) {
				++flips;
			}
		}
	}
	if (n <= 200 || static_cast<float>(flips) / static_cast<float>(n) <= 0.18f) {
		return false;
	}
	// Several small islands (dots) also have a high edge ratio. Hatch is one mass.
	std::vector<uint8_t> seen(static_cast<size_t>(w * h), 0);
	int ccs = 0;
	int minx = w;
	int miny = h;
	int maxx = -1;
	int maxy = -1;
	std::vector<int> st;
	for (int i = 0; i < w * h; ++i) {
		if (raw[static_cast<size_t>(i)] != static_cast<uint8_t>(lab) ||
			seen[static_cast<size_t>(i)]) {
			continue;
		}
		++ccs;
		if (ccs > 2) {
			return false;
		}
		st.clear();
		st.push_back(i);
		seen[static_cast<size_t>(i)] = 1;
		while (!st.empty()) {
			const int cur = st.back();
			st.pop_back();
			const int x = cur % w;
			const int y = cur / w;
			minx = std::min(minx, x);
			miny = std::min(miny, y);
			maxx = std::max(maxx, x);
			maxy = std::max(maxy, y);
			const int nb[4] = {x > 0 ? cur - 1 : -1, x + 1 < w ? cur + 1 : -1, y > 0 ? cur - w : -1,
							   y + 1 < h ? cur + w : -1};
			for (int k : nb) {
				if (k < 0 || seen[static_cast<size_t>(k)] ||
					raw[static_cast<size_t>(k)] != static_cast<uint8_t>(lab)) {
					continue;
				}
				seen[static_cast<size_t>(k)] = 1;
				st.push_back(k);
			}
		}
	}
	// One mass whose bbox centre is empty is a ring / C, not hatch.
	if (ccs == 1 && minx <= maxx) {
		const int cx = (minx + maxx) / 2;
		const int cy = (miny + maxy) / 2;
		if (raw[static_cast<size_t>(cy * w + cx)] != static_cast<uint8_t>(lab)) {
			return false;
		}
	}
	return true;
}

void dilate(std::vector<uint8_t>& fg, int w, int h, int times) {
	for (int t = 0; t < times; ++t) {
		std::vector<uint8_t> src = fg;
		for (int y = 0; y < h; ++y) {
			for (int x = 0; x < w; ++x) {
				if (src[static_cast<size_t>(y * w + x)] != 0) {
					continue;
				}
				bool grow = false;
				for (int dy = -1; dy <= 1 && !grow; ++dy) {
					for (int dx = -1; dx <= 1 && !grow; ++dx) {
						const int nx = x + dx;
						const int ny = y + dy;
						if (nx >= 0 && ny >= 0 && nx < w && ny < h &&
							src[static_cast<size_t>(ny * w + nx)] != 0) {
							grow = true;
						}
					}
				}
				if (grow) {
					fg[static_cast<size_t>(y * w + x)] = 1;
				}
			}
		}
	}
}

void erode(std::vector<uint8_t>& fg, int w, int h, int times) {
	for (int t = 0; t < times; ++t) {
		std::vector<uint8_t> src = fg;
		for (int y = 0; y < h; ++y) {
			for (int x = 0; x < w; ++x) {
				if (src[static_cast<size_t>(y * w + x)] == 0) {
					continue;
				}
				bool keep = true;
				for (int dy = -1; dy <= 1 && keep; ++dy) {
					for (int dx = -1; dx <= 1 && keep; ++dx) {
						const int nx = x + dx;
						const int ny = y + dy;
						if (nx < 0 || ny < 0 || nx >= w || ny >= h ||
							src[static_cast<size_t>(ny * w + nx)] == 0) {
							keep = false;
						}
					}
				}
				if (!keep) {
					fg[static_cast<size_t>(y * w + x)] = 0;
				}
			}
		}
	}
}

void fitMask(std::vector<uint8_t>& fg, int w, int h, int fitPx) {
	if (fitPx == 0 || w < 1 || h < 1 || fg.size() < static_cast<size_t>(w * h)) {
		return;
	}
	if (fitPx > 0) {
		dilate(fg, w, h, fitPx);
		return;
	}
	const int k = -fitPx;
	const int nPx = w * h;
	std::vector<uint8_t> seen(static_cast<size_t>(nPx), 0);
	std::vector<uint8_t> keepSmall(static_cast<size_t>(nPx), 0);
	std::vector<int> st;
	std::vector<int> comp;
	for (int i = 0; i < nPx; ++i) {
		if (fg[static_cast<size_t>(i)] == 0 || seen[static_cast<size_t>(i)]) {
			continue;
		}
		st.clear();
		comp.clear();
		st.push_back(i);
		seen[static_cast<size_t>(i)] = 1;
		int minx = w, miny = h, maxx = -1, maxy = -1;
		while (!st.empty()) {
			const int cur = st.back();
			st.pop_back();
			comp.push_back(cur);
			const int x = cur % w;
			const int y = cur / w;
			minx = std::min(minx, x);
			miny = std::min(miny, y);
			maxx = std::max(maxx, x);
			maxy = std::max(maxy, y);
			const int nb[4] = {x > 0 ? cur - 1 : -1, x + 1 < w ? cur + 1 : -1, y > 0 ? cur - w : -1,
							   y + 1 < h ? cur + w : -1};
			for (int n : nb) {
				if (n < 0 || seen[static_cast<size_t>(n)] || fg[static_cast<size_t>(n)] == 0) {
					continue;
				}
				seen[static_cast<size_t>(n)] = 1;
				st.push_back(n);
			}
		}
		const int minSide = std::min(maxx - minx + 1, maxy - miny + 1);
		if (minSide <= 2 * k) {
			for (int idx : comp) {
				keepSmall[static_cast<size_t>(idx)] = 1;
			}
		}
	}
	erode(fg, w, h, k);
	for (int i = 0; i < nPx; ++i) {
		if (keepSmall[static_cast<size_t>(i)]) {
			fg[static_cast<size_t>(i)] = 1;
		}
	}
}

bool tryStroke(const std::vector<uint8_t>& fg, const std::vector<glm::vec2>& outer, int w, int h,
			   const TraceSettings& s, const Work& work, TraceShape& shape,
			   const std::vector<glm::vec2>* hole) {
	float area = shoelace(outer);
	float peri = perimeter(outer);
	if (hole) {
		area = std::max(0.f, area - shoelace(*hole));
		peri += perimeter(*hole);
	}
	if (area < 8.f || peri < 16.f) {
		return false;
	}
	const float width = 2.f * area / peri;
	const float circ =
		(4.f * 3.14159265f * shoelace(outer)) / (perimeter(outer) * perimeter(outer) + 1e-6f);
	if (width < 2.f || width > 0.38f * static_cast<float>(std::min(w, h))) {
		return false;
	}
	if (!hole && circ > 0.55f) {
		return false;
	}
	std::vector<uint8_t> thin = fg;
	erode(thin, w, h, std::max(1, static_cast<int>(width * 0.45f)));
	auto loops = marchingLoops(thin, w, h);
	if (loops.empty()) {
		return false;
	}
	std::sort(loops.begin(), loops.end(),
			  [](const auto& a, const auto& b) { return perimeter(a) > perimeter(b); });
	auto center = loops.front();
	if (center.size() < 2) {
		return false;
	}
	// A bitten square erodes to a short blob. A U / ribbon keeps a long spine.
	if (!hole && !s.preferStroke && perimeter(center) < 5.f * width) {
		return false;
	}
	finishStrokeCenterline(shape, std::move(center), work, s, width);
	return !shape.path.empty();
}

void outlinePlatePotrace(const std::vector<uint8_t>& fg, const TraceSettings& s, const Work& work,
						 TracePlate& plate) {
	if (work.w < 1 || work.h < 1 || fg.size() < static_cast<size_t>(work.w * work.h) ||
		work.drawW <= 0.f || work.drawH <= 0.f) {
		return;
	}
	ecs::CWorkingRaster wr;
	wr.w = work.w;
	wr.h = work.h;
	wr.drawX = work.drawX;
	wr.drawY = work.drawY;
	wr.drawW = work.drawW;
	wr.drawH = work.drawH;
	wr.grey.assign(static_cast<size_t>(work.w * work.h), 255);
	for (size_t i = 0; i < wr.grey.size(); ++i) {
		if (fg[i]) {
			wr.grey[i] = 0;
		}
	}

	ecs::PotraceSettings ps;
	ps.outputPolylines = s.outputPolylines;
	ps.traceHoles = s.traceHoles;
	ps.turdsize = std::max(0, s.turdsize);
	ps.alphamax = s.alphamax;
	ps.opticurve = s.opticurve;
	ps.opttolerance = s.opttolerance;
	ps.curveResolution = s.curveResolution;

	ecs::CPaths bag;
	potrace::runPotrace(wr, ps, bag);
	if (bag.paths.empty()) {
		return;
	}

	struct Island {
		ecs::CPath path;
		std::vector<glm::vec2> loop;
		float area = 0.f;
	};
	std::vector<Island> islands;
	islands.reserve(bag.paths.size());
	for (auto& path : bag.paths) {
		if (path.empty()) {
			continue;
		}
		auto contours = path::flattenPathContours(path, 0.35f);
		if (contours.empty() || contours.front().size() < 3) {
			continue;
		}
		Island isl;
		isl.path = std::move(path);
		isl.loop = std::move(contours.front());
		isl.area = shoelace(isl.loop);
		if (isl.area < s.despeckleArea) {
			continue;
		}
		islands.push_back(std::move(isl));
	}
	std::sort(islands.begin(), islands.end(),
			  [](const Island& a, const Island& b) { return a.area > b.area; });

	std::vector<char> used(islands.size(), 0);
	for (size_t i = 0; i < islands.size(); ++i) {
		if (used[i]) {
			continue;
		}
		TraceShape shape;
		shape.kind = ShapeKind::Path;
		shape.path = std::move(islands[i].path);
		for (size_t j = i + 1; j < islands.size(); ++j) {
			if (used[j]) {
				continue;
			}
			const glm::vec2 mid = contourCentroid(islands[j].loop);
			if (pointInPoly(mid, islands[i].loop) && loopInside(islands[j].loop, islands[i].loop)) {
				appendPath(shape.path, islands[j].path);
				shape.evenOdd = 1;
				used[j] = 1;
				continue;
			}
			const float ar = islands[i].area > 1e-6f ? islands[j].area / islands[i].area : 0.f;
			if (ar > 0.88f && pointInPoly(mid, islands[i].loop)) {
				used[j] = 1;
			}
		}
		used[i] = 1;
		if (!shape.path.empty()) {
			plate.shapes.push_back(std::move(shape));
		}
	}
}

bool potraceFgToShape(const std::vector<uint8_t>& fg, const TraceSettings& s, const Work& work,
					  TraceShape& shape) {
	TracePlate tmp;
	outlinePlatePotrace(fg, s, work, tmp);
	if (tmp.shapes.empty()) {
		return false;
	}
	shape = std::move(tmp.shapes.front());
	shape.kind = ShapeKind::Path;
	shape.stroked = 0;
	if (tmp.shapes.size() > 1) {
		for (size_t i = 1; i < tmp.shapes.size(); ++i) {
			appendPath(shape.path, tmp.shapes[i].path);
			shape.evenOdd = 1;
		}
	}
	return !shape.path.empty();
}

bool potraceExistingShape(TraceShape& shape) {
	glm::vec2 mn;
	glm::vec2 mx;
	shapeBoundsMm(shape, mn, mx);
	if (mx.x <= mn.x || mx.y <= mn.y) {
		return false;
	}
	mn -= glm::vec2{2.f, 2.f};
	mx += glm::vec2{2.f, 2.f};
	const float spanX = std::max(4.f, mx.x - mn.x);
	const float spanY = std::max(4.f, mx.y - mn.y);
	const float scale = 384.f / std::max(spanX, spanY);
	const int gw = std::max(8, static_cast<int>(std::ceil(spanX * scale)));
	const int gh = std::max(8, static_cast<int>(std::ceil(spanY * scale)));
	std::vector<uint8_t> fg(static_cast<size_t>(gw * gh), 0);
	for (int y = 0; y < gh; ++y) {
		for (int x = 0; x < gw; ++x) {
			const glm::vec2 q{
				mn.x + (static_cast<float>(x) + 0.5f) * spanX / static_cast<float>(gw),
				mn.y + (static_cast<float>(y) + 0.5f) * spanY / static_cast<float>(gh)};
			if (shapeContainsMm(shape, q)) {
				fg[static_cast<size_t>(y * gw + x)] = 1;
			}
		}
	}
	Work work;
	work.w = gw;
	work.h = gh;
	work.drawX = mn.x;
	work.drawY = mn.y;
	work.drawW = spanX;
	work.drawH = spanY;
	TraceSettings ps;
	ps.despeckleArea = 2.f;
	TraceShape next = shape;
	if (!potraceFgToShape(fg, ps, work, next)) {
		return false;
	}
	shape = std::move(next);
	return true;
}

} // namespace detail
} // namespace trace
} // namespace rigkit

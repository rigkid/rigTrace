// Headless smoke: colour plates - square, disk, pudding, hole, fat U.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include <glm/glm.hpp>

#include "CPath.h"
#include "CPaths.h"
#include "Image.h"
#include "Raster.h"
#include "Trace.h"
#include "TraceStack.h"

namespace {

rigkit::pixel::Raster makeRgba(int w, int h, unsigned char r, unsigned char g, unsigned char b) {
	rigkit::pixel::Raster img;
	img.width = w;
	img.height = h;
	img.rgba.assign(static_cast<size_t>(w * h * 4), 255);
	for (int i = 0; i < w * h; ++i) {
		unsigned char* p = img.rgba.data() + static_cast<size_t>(i * 4);
		p[0] = r;
		p[1] = g;
		p[2] = b;
		p[3] = 255;
	}
	return img;
}

void put(rigkit::pixel::Raster& img, int x, int y, unsigned char r, unsigned char g, unsigned char b) {
	if (x < 0 || y < 0 || x >= img.width || y >= img.height) {
		return;
	}
	unsigned char* p = img.rgba.data() + static_cast<size_t>((y * img.width + x) * 4);
	p[0] = r;
	p[1] = g;
	p[2] = b;
	p[3] = 255;
}

void fillRect(rigkit::pixel::Raster& img, int x0, int y0, int x1, int y1, unsigned char r,
			  unsigned char g, unsigned char b) {
	for (int y = y0; y < y1; ++y) {
		for (int x = x0; x < x1; ++x) {
			put(img, x, y, r, g, b);
		}
	}
}

void fillCircle(rigkit::pixel::Raster& img, float cx, float cy, float rad, unsigned char r,
				unsigned char g, unsigned char b) {
	const int x0 = static_cast<int>(cx - rad - 1.f);
	const int y0 = static_cast<int>(cy - rad - 1.f);
	const int x1 = static_cast<int>(cx + rad + 2.f);
	const int y1 = static_cast<int>(cy + rad + 2.f);
	for (int y = y0; y < y1; ++y) {
		for (int x = x0; x < x1; ++x) {
			const float dx = static_cast<float>(x) + 0.5f - cx;
			const float dy = static_cast<float>(y) + 0.5f - cy;
			if (dx * dx + dy * dy <= rad * rad) {
				put(img, x, y, r, g, b);
			}
		}
	}
}

void fillRoundRect(rigkit::pixel::Raster& img, float x0, float y0, float x1, float y1, float rad,
				   unsigned char r, unsigned char g, unsigned char b) {
	const float mnX = std::min(x0, x1);
	const float mnY = std::min(y0, y1);
	const float mxX = std::max(x0, x1);
	const float mxY = std::max(y0, y1);
	rad = std::clamp(rad, 0.f, 0.5f * std::min(mxX - mnX, mxY - mnY));
	const int ix0 = static_cast<int>(mnX);
	const int iy0 = static_cast<int>(mnY);
	const int ix1 = static_cast<int>(mxX + 1.f);
	const int iy1 = static_cast<int>(mxY + 1.f);
	for (int y = iy0; y < iy1; ++y) {
		for (int x = ix0; x < ix1; ++x) {
			const float px = static_cast<float>(x) + 0.5f;
			const float py = static_cast<float>(y) + 0.5f;
			if (px < mnX || px > mxX || py < mnY || py > mxY) {
				continue;
			}
			bool inside = true;
			if (px < mnX + rad && py < mnY + rad) {
				inside = std::hypot(px - (mnX + rad), py - (mnY + rad)) <= rad;
			} else if (px > mxX - rad && py < mnY + rad) {
				inside = std::hypot(px - (mxX - rad), py - (mnY + rad)) <= rad;
			} else if (px > mxX - rad && py > mxY - rad) {
				inside = std::hypot(px - (mxX - rad), py - (mxY - rad)) <= rad;
			} else if (px < mnX + rad && py > mxY - rad) {
				inside = std::hypot(px - (mnX + rad), py - (mxY - rad)) <= rad;
			}
			if (inside) {
				put(img, x, y, r, g, b);
			}
		}
	}
}

void fillEllipse(rigkit::pixel::Raster& img, float cx, float cy, float rx, float ry, unsigned char r,
				 unsigned char g, unsigned char b) {
	const int x0 = static_cast<int>(cx - rx - 1.f);
	const int y0 = static_cast<int>(cy - ry - 1.f);
	const int x1 = static_cast<int>(cx + rx + 2.f);
	const int y1 = static_cast<int>(cy + ry + 2.f);
	for (int y = y0; y < y1; ++y) {
		for (int x = x0; x < x1; ++x) {
			const float dx = (static_cast<float>(x) + 0.5f - cx) / rx;
			const float dy = (static_cast<float>(y) + 0.5f - cy) / ry;
			if (dx * dx + dy * dy <= 1.f) {
				put(img, x, y, r, g, b);
			}
		}
	}
}

void countCmds(const rigkit::ecs::CPath& path, int& lines, int& cubics, int& closes) {
	for (const auto& c : path.commands) {
		if (c.type == rigkit::ecs::CPath::Cmd::LineTo) {
			++lines;
		} else if (c.type == rigkit::ecs::CPath::Cmd::CubicTo) {
			++cubics;
		} else if (c.type == rigkit::ecs::CPath::Cmd::Close) {
			++closes;
		}
	}
}

bool isSquarePath(const rigkit::ecs::CPath& path) {
	std::vector<glm::vec2> v;
	for (const auto& c : path.commands) {
		if (c.type == rigkit::ecs::CPath::Cmd::MoveTo ||
			c.type == rigkit::ecs::CPath::Cmd::LineTo) {
			v.push_back(c.p);
		}
	}
	if (v.size() < 4) {
		return false;
	}
	if (glm::length(v.back() - v.front()) < 1e-3f) {
		v.pop_back();
	}
	if (v.size() != 4) {
		return false;
	}
	float side[4];
	for (int i = 0; i < 4; ++i) {
		side[i] = glm::length(v[(i + 1) % 4] - v[i]);
		if (side[i] < 1.f) {
			return false;
		}
	}
	const float mean = 0.25f * (side[0] + side[1] + side[2] + side[3]);
	for (float s : side) {
		if (std::abs(s - mean) / mean > 0.08f) {
			return false;
		}
	}
	for (int i = 0; i < 4; ++i) {
		const glm::vec2 a = glm::normalize(v[(i + 1) % 4] - v[i]);
		const glm::vec2 b = glm::normalize(v[(i + 2) % 4] - v[(i + 1) % 4]);
		if (std::abs(glm::dot(a, b)) > 0.12f) {
			return false;
		}
	}
	return true;
}

void pathBounds(const rigkit::ecs::CPath& path, glm::vec2& mn, glm::vec2& mx) {
	mn = {1e12f, 1e12f};
	mx = {-1e12f, -1e12f};
	for (const auto& c : path.commands) {
		if (c.type == rigkit::ecs::CPath::Cmd::Close) {
			continue;
		}
		mn = glm::min(mn, c.p);
		mx = glm::max(mx, c.p);
		if (c.type == rigkit::ecs::CPath::Cmd::CubicTo) {
			mn = glm::min(mn, c.c1);
			mx = glm::max(mx, c.c1);
			mn = glm::min(mn, c.c2);
			mx = glm::max(mx, c.c2);
		}
	}
}

bool yellowish(const glm::vec4& c) {
	return c.r > 0.55f && c.g > 0.45f && c.b < 0.45f;
}

bool greenish(const glm::vec4& c) {
	return c.g > 0.40f && c.g > c.r + 0.08f && c.g > c.b;
}

bool pinkish(const glm::vec4& c) {
	return c.r > 0.55f && c.g > 0.40f && c.b > 0.45f && c.r >= c.g;
}

bool blackish(const glm::vec4& c) {
	return std::max(c.r, std::max(c.g, c.b)) < 0.22f;
}

bool whitish(const glm::vec4& c) {
	const float mx = std::max(c.r, std::max(c.g, c.b));
	const float mn = std::min(c.r, std::min(c.g, c.b));
	return mx > 0.82f && (mx - mn) < 0.16f;
}

bool plateMatchesPixel(const glm::vec4& plate, unsigned char r, unsigned char g, unsigned char b) {
	const float dr = plate.r * 255.f - static_cast<float>(r);
	const float dg = plate.g * 255.f - static_cast<float>(g);
	const float db = plate.b * 255.f - static_cast<float>(b);
	return (dr * dr + dg * dg + db * db) < 70.f * 70.f;
}

float coverageAgree(const rigkit::pixel::Raster& img, const rigkit::trace::TraceStack& stack,
					float drawW, float drawH) {
	if (img.width < 1 || img.height < 1) {
		return 0.f;
	}
	auto pix = [&](int x, int y) -> const unsigned char* {
		return img.rgba.data() + static_cast<size_t>((y * img.width + x) * 4);
	};
	auto sameSrc = [](const unsigned char* a, const unsigned char* b) {
		const int dr = static_cast<int>(a[0]) - static_cast<int>(b[0]);
		const int dg = static_cast<int>(a[1]) - static_cast<int>(b[1]);
		const int db = static_cast<int>(a[2]) - static_cast<int>(b[2]);
		return dr * dr + dg * dg + db * db < 40 * 40;
	};
	int agree = 0;
	int total = 0;
	for (int y = 1; y < img.height - 1; ++y) {
		for (int x = 1; x < img.width - 1; ++x) {
			const unsigned char* p = pix(x, y);
			if (!sameSrc(p, pix(x - 1, y)) || !sameSrc(p, pix(x + 1, y)) ||
				!sameSrc(p, pix(x, y - 1)) || !sameSrc(p, pix(x, y + 1))) {
				continue;
			}
			const float mx = (static_cast<float>(x) + 0.5f) * drawW / static_cast<float>(img.width);
			const float my =
				(static_cast<float>(y) + 0.5f) * drawH / static_cast<float>(img.height);
			const int hit = rigkit::trace::hitPlate(stack, mx, my);
			++total;
			if (hit >= 0 &&
				plateMatchesPixel(stack.plates[static_cast<size_t>(hit)].color, p[0], p[1], p[2])) {
				++agree;
			}
		}
	}
	return total > 0 ? static_cast<float>(agree) / static_cast<float>(total) : 0.f;
}

bool hasKind(const rigkit::trace::TracePlate& plate, rigkit::trace::ShapeKind kind) {
	for (const auto& shape : plate.shapes) {
		if (shape.kind == kind) {
			return true;
		}
	}
	return false;
}

const rigkit::trace::TraceShape* firstShape(const rigkit::trace::TracePlate& plate) {
	return plate.shapes.empty() ? nullptr : &plate.shapes.front();
}

rigkit::trace::TraceSettings classifyOn() {
	rigkit::trace::TraceSettings s;
	s.classifyShapes = true;
	return s;
}

} // namespace

int main(int argc, char** argv) {
	{
		auto img = makeRgba(64, 64, 255, 255, 255);
		fillRect(img, 12, 12, 52, 52, 0, 0, 0);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = false;
		s.dropBackground = true;
		s.despeckleArea = 8.f;
		rigkit::trace::TraceStack stack;
		const int n = rigkit::trace::runStack(img, s, stack, 0.f, 0.f, 64.f, 64.f);
		int linePlate = -1;
		const rigkit::trace::TraceShape* mark = nullptr;
		for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
			const auto& plate = stack.plates[static_cast<size_t>(i)];
			if (!plate.isField && !plate.shapes.empty()) {
				linePlate = i;
				mark = &plate.shapes.front();
				break;
			}
		}
		std::printf("square: plates=%d kind=%s stroked=%d w=%.1f\n", n,
					mark ? rigkit::trace::shapeKindName(mark->kind) : "none",
					mark ? static_cast<int>(mark->stroked) : 0, mark ? mark->strokeWidth : 0.f);
		if (!mark || mark->kind != rigkit::trace::ShapeKind::Line || !mark->stroked) {
			std::fprintf(stderr, "trace_smoke: square was not a Line\n");
			return 1;
		}
		if (!rigkit::trace::applyShapeKind(stack, linePlate, 0, rigkit::trace::ShapeKind::Line)) {
			std::fprintf(stderr, "trace_smoke: applyShapeKind Line failed\n");
			return 1;
		}
		mark = firstShape(stack.plates[static_cast<size_t>(linePlate)]);
		if (!mark || mark->kind != rigkit::trace::ShapeKind::Line) {
			std::fprintf(stderr, "trace_smoke: applyShapeKind Line did not stay Line\n");
			return 1;
		}
		if (!rigkit::trace::expandShape(stack, linePlate, 0)) {
			std::fprintf(stderr, "trace_smoke: expand square Line failed\n");
			return 1;
		}
		const auto* expanded = firstShape(stack.plates[static_cast<size_t>(linePlate)]);
		if (!expanded || expanded->kind != rigkit::trace::ShapeKind::Rect) {
			std::fprintf(stderr, "trace_smoke: Expand did not yield Rect\n");
			return 1;
		}
	}

	{
		auto disk = makeRgba(64, 64, 255, 255, 255);
		fillCircle(disk, 32.f, 32.f, 16.f, 0, 0, 0);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = false;
		s.dropBackground = true;
		rigkit::ecs::CPaths circ;
		const int cn = rigkit::trace::run(disk, s, circ, 0.f, 0.f, 64.f, 64.f);
		int clines = 0;
		int ccubics = 0;
		int ccloses = 0;
		if (!circ.paths.empty()) {
			countCmds(circ.paths.front(), clines, ccubics, ccloses);
		}
		std::printf("circle: paths=%d lines=%d cubics=%d closes=%d\n", cn, clines, ccubics,
					ccloses);
		if (cn < 1 || ccubics < 4) {
			std::fprintf(stderr, "trace_smoke: disk did not emit circle cubics\n");
			return 1;
		}
		if (!circ.paths.empty() && circ.isFilled(0) && circ.isStroked(0)) {
			std::fprintf(stderr, "trace_smoke: fill plate was also stroked\n");
			return 1;
		}
	}

	{
		// Default (unclassified) square: 4 LineTo vertices, 0 cubics, equal sides, right angle.
		auto square = makeRgba(64, 64, 255, 255, 255);
		fillRect(square, 12, 12, 52, 52, 0, 0, 0);
		rigkit::trace::TraceSettings ts;
		ts.hueDetect = false;
		ts.inkCount = 2;
		ts.posterizeLevels = 2;
		ts.keepBackground = false;
		ts.dropBackground = true;
		rigkit::ecs::CPaths traced;
		const int n = rigkit::trace::run(square, ts, traced, 0.f, 0.f, 64.f, 64.f);
		int lines = 0;
		int cubics = 0;
		std::vector<glm::vec2> verts;
		for (const auto& path : traced.paths) {
			for (const auto& c : path.commands) {
				if (c.type == rigkit::ecs::CPath::Cmd::LineTo) {
					++lines;
				} else if (c.type == rigkit::ecs::CPath::Cmd::CubicTo) {
					++cubics;
				}
				if (c.type == rigkit::ecs::CPath::Cmd::MoveTo ||
					c.type == rigkit::ecs::CPath::Cmd::LineTo) {
					verts.push_back(c.p);
				}
			}
			break;
		}
		std::printf("square (unclassified): paths=%d lines=%d cubics=%d verts=%d\n", n, lines,
					cubics, static_cast<int>(verts.size()));
		if (n <= 0 || cubics != 0 || verts.size() < 4) {
			std::fprintf(stderr,
						 "trace_smoke: square was not LineTos (paths=%d lines=%d cubics=%d)\n", n,
						 lines, cubics);
			return 1;
		}
		if (glm::length(verts.back() - verts.front()) < 1e-3f) {
			verts.pop_back();
		}
		// Potrace corner segments emit edge midpoints between corners; strip collinear
		// midpoints so the geometric corner check tests the actual polygon corners.
		std::vector<glm::vec2> corners;
		for (size_t i = 0; i < verts.size(); ++i) {
			const glm::vec2& prev = verts[(i + verts.size() - 1) % verts.size()];
			const glm::vec2& cur = verts[i];
			const glm::vec2& next = verts[(i + 1) % verts.size()];
			const glm::vec2 a = cur - prev;
			const glm::vec2 b = next - cur;
			const float la = glm::length(a);
			const float lb = glm::length(b);
			if (la < 1e-4f || lb < 1e-4f) {
				continue;
			}
			const float cross = std::abs(a.x * b.y - a.y * b.x) / (la * lb);
			if (cross > 1e-2f) {
				corners.push_back(cur);
			}
		}
		if (corners.size() != 4) {
			std::fprintf(stderr, "trace_smoke: square corner count %d (want 4)\n",
						 static_cast<int>(corners.size()));
			return 1;
		}
		const float s0 = glm::length(corners[1] - corners[0]);
		const float s1 = glm::length(corners[2] - corners[1]);
		if (s0 < 1.f || std::abs(s0 - s1) / s0 > 0.08f) {
			std::fprintf(stderr, "trace_smoke: sides not equal (%.2f vs %.2f)\n", s0, s1);
			return 1;
		}
		const glm::vec2 e0 = glm::normalize(corners[1] - corners[0]);
		const glm::vec2 e1 = glm::normalize(corners[2] - corners[1]);
		if (std::abs(glm::dot(e0, e1)) > 0.12f) {
			std::fprintf(stderr, "trace_smoke: corner not square (dot=%.3f)\n", glm::dot(e0, e1));
			return 1;
		}
	}

	{
		// Default panel path: hue bins + greys then merge down to inkCount.
		// Six flat inks, one merge (white into a neighbour) - not yellow into green.
		auto swatch = makeRgba(48, 48, 255, 255, 255);
		const std::uint8_t inks[][3] = {{220, 40, 40},	{40, 180, 60}, {40, 80, 210},
										{240, 220, 40}, {20, 20, 20},  {240, 240, 240}};
		for (int y = 0; y < 48; ++y) {
			for (int x = 0; x < 48; ++x) {
				const int band = (x / 8) % 6;
				put(swatch, x, y, inks[band][0], inks[band][1], inks[band][2]);
			}
		}
		rigkit::trace::TraceSettings hueTs;
		hueTs.hueDetect = true;
		hueTs.inkCount = 5;
		hueTs.hueBins = 4;
		hueTs.posterizeLevels = 4;
		hueTs.keepBackground = true;
		hueTs.dropBackground = false;
		rigkit::trace::TraceStack hueStack;
		const int hn = rigkit::trace::runStack(swatch, hueTs, hueStack, 0.f, 0.f, 48.f, 48.f);
		std::printf("hue merge: plates=%d field=%d\n", hn,
					!hueStack.plates.empty() ? static_cast<int>(hueStack.plates.front().isField)
											 : 0);
		if (hn < 5 || hueStack.plates.size() < 5 || !hueStack.plates.front().isField) {
			std::fprintf(stderr, "trace_smoke: hue merge kept %d plates (need Field + 4 inks)\n",
						 hn);
			return 1;
		}

		// Nested accents (blue field, green body, pink dots, black + yellow).
		// Closest-pair RGB used to swallow the marks into green and drop the field.
		auto fillDiskInt = [](rigkit::pixel::Raster& img, int cx, int cy, int rad, std::uint8_t r,
							  std::uint8_t g, std::uint8_t b) {
			const int r2 = rad * rad;
			for (int y = cy - rad; y <= cy + rad; ++y) {
				for (int x = cx - rad; x <= cx + rad; ++x) {
					const int dx = x - cx;
					const int dy = y - cy;
					if (dx * dx + dy * dy <= r2) {
						put(img, x, y, r, g, b);
					}
				}
			}
		};
		auto pad = makeRgba(160, 120, 70, 90, 200);
		fillDiskInt(pad, 52, 60, 34, 80, 190, 100);
		fillDiskInt(pad, 108, 60, 34, 80, 190, 100);
		fillRect(pad, 52, 26, 108, 94, 80, 190, 100);
		fillDiskInt(pad, 36, 38, 7, 240, 170, 170);
		fillDiskInt(pad, 124, 38, 7, 240, 170, 170);
		fillDiskInt(pad, 36, 82, 7, 240, 170, 170);
		fillDiskInt(pad, 124, 82, 7, 240, 170, 170);
		fillDiskInt(pad, 64, 60, 8, 20, 20, 20);
		fillRect(pad, 78, 54, 90, 66, 250, 220, 40);
		fillRect(pad, 92, 54, 104, 66, 245, 245, 230);
		fillDiskInt(pad, 114, 60, 8, 20, 20, 20);
		rigkit::trace::TraceSettings padTs = hueTs;
		padTs.hueBins = 5;
		padTs.satFloor = 0.12f;
		rigkit::trace::TraceStack padStack;
		const int pn = rigkit::trace::runStack(pad, padTs, padStack, 0.f, 0.f, 160.f, 120.f);
		int sawField = 0;
		int sawGreen = 0;
		int sawPink = 0;
		int sawBlack = 0;
		int sawYellow = 0;
		for (const auto& plate : padStack.plates) {
			if (plate.isField) {
				++sawField;
			}
			const std::string name = rigkit::trace::plateInkName(plate);
			if (name == "Green") {
				++sawGreen;
			} else if (name == "Red" || name == "Magenta") {
				++sawPink;
			} else if (name == "Black") {
				++sawBlack;
			} else if (name == "Yellow") {
				++sawYellow;
			}
		}
		std::printf("nested accents: plates=%d field=%d green=%d pink=%d black=%d yellow=%d\n", pn,
					sawField, sawGreen, sawPink, sawBlack, sawYellow);
		if (pn < 4 || !sawField || !sawGreen || !sawPink || (!sawBlack && !sawYellow)) {
			std::fprintf(stderr,
						 "trace_smoke: nested accents collapsed (plates=%d field=%d green=%d "
						 "pink=%d black=%d yellow=%d)\n",
						 pn, sawField, sawGreen, sawPink, sawBlack, sawYellow);
			return 1;
		}

		// Bone + pink cap + five yellow dots. Select-colour outline, not a
		// page-wide capsule and not yellow eaten by the body.
		auto bone = makeRgba(160, 100, 70, 90, 200);
		fillDiskInt(bone, 50, 50, 30, 90, 55, 35);
		fillDiskInt(bone, 110, 50, 30, 90, 55, 35);
		fillRect(bone, 50, 20, 110, 80, 90, 55, 35);
		for (int y = 58; y < 82; ++y) {
			for (int x = 20; x < 140; ++x) {
				std::uint8_t* p = bone.rgba.data() + static_cast<size_t>((y * 160 + x) * 4);
				if (p[0] == 90 && p[1] == 55 && p[2] == 35) {
					p[0] = 230;
					p[1] = 140;
					p[2] = 170;
				}
			}
		}
		const int dots[5][2] = {{48, 36}, {70, 34}, {90, 34}, {110, 36}, {80, 48}};
		for (const auto& d : dots) {
			fillDiskInt(bone, d[0], d[1], 5, 250, 220, 40);
		}
		rigkit::trace::TraceSettings boneTs;
		boneTs.hueDetect = true;
		boneTs.inkCount = 5;
		boneTs.satFloor = 0.14f;
		boneTs.keepBackground = true;
		boneTs.dropBackground = false;
		boneTs.completeUnder = false;
		rigkit::trace::TraceStack boneStack;
		const int bn = rigkit::trace::runStack(bone, boneTs, boneStack, 0.f, 0.f, 160.f, 100.f);
		int boneField = 0;
		int boneYellowMoves = 0;
		int bonePink = 0;
		int boneBodyPath = 0;
		int boneCapsule = 0;
		for (const auto& plate : boneStack.plates) {
			if (plate.isField) {
				++boneField;
				continue;
			}
			const std::string name = rigkit::trace::plateInkName(plate);
			for (const auto& shape : plate.shapes) {
				if (shape.kind == rigkit::trace::ShapeKind::Capsule) {
					++boneCapsule;
				}
				if (name == "Yellow") {
					for (const auto& c : shape.path.commands) {
						if (c.type == rigkit::ecs::CPath::Cmd::MoveTo) {
							++boneYellowMoves;
						}
					}
				} else if (plate.color.r > 0.7f && plate.color.b > 0.45f && plate.color.g < 0.75f) {
					++bonePink;
				} else if (shape.kind == rigkit::trace::ShapeKind::Path) {
					++boneBodyPath;
				}
			}
		}
		std::printf("bone: plates=%d field=%d yellowMoves=%d pink=%d bodyPath=%d capsule=%d\n", bn,
					boneField, boneYellowMoves, bonePink, boneBodyPath, boneCapsule);
		if (bn < 4 || !boneField || boneYellowMoves < 5 || !bonePink || !boneBodyPath ||
			boneCapsule > 0) {
			std::fprintf(stderr,
						 "trace_smoke: bone outline failed (plates=%d field=%d yellowMoves=%d "
						 "pink=%d bodyPath=%d capsule=%d)\n",
						 bn, boneField, boneYellowMoves, bonePink, boneBodyPath, boneCapsule);
			return 1;
		}
		int yellowIdx = -1;
		glm::vec4 yellowCol{};
		for (int i = 0; i < static_cast<int>(boneStack.plates.size()); ++i) {
			const auto& plate = boneStack.plates[static_cast<size_t>(i)];
			if (!plate.isField && rigkit::trace::plateInkName(plate) == "Yellow") {
				yellowIdx = i;
				yellowCol = plate.color;
				break;
			}
		}
		if (yellowIdx < 0) {
			std::fprintf(stderr, "trace_smoke: bone lock needs a Yellow plate\n");
			return 1;
		}
		boneStack.plates[static_cast<size_t>(yellowIdx)].included = false;
		boneStack.plates[static_cast<size_t>(yellowIdx)].locked = true;
		boneTs.inkCount = 4;
		boneTs.satFloor = 0.22f;
		rigkit::trace::TraceStack lockedStack;
		const int ln = rigkit::trace::runStack(bone, boneTs, lockedStack, 0.f, 0.f, 160.f, 100.f,
											   nullptr, &boneStack);
		int lockedYellow = 0;
		int unlockedYellow = 0;
		for (const auto& plate : lockedStack.plates) {
			const bool sameCol = std::abs(plate.color.r - yellowCol.r) < 0.02f &&
								 std::abs(plate.color.g - yellowCol.g) < 0.02f &&
								 std::abs(plate.color.b - yellowCol.b) < 0.02f;
			const bool yellow =
				!plate.isField && (rigkit::trace::plateInkName(plate) == "Yellow" || sameCol);
			if (plate.locked && !plate.included) {
				if (!sameCol) {
					std::fprintf(stderr, "trace_smoke: locked plate colour changed\n");
					return 1;
				}
				++lockedYellow;
			} else if (yellow) {
				++unlockedYellow;
			}
		}
		std::printf("bone lock: plates=%d locked=%d unlockedYellow=%d\n", ln, lockedYellow,
					unlockedYellow);
		if (ln < 2 || lockedYellow != 1 || unlockedYellow != 0) {
			std::fprintf(stderr,
						 "trace_smoke: locked-off yellow retune failed (plates=%d locked=%d "
						 "unlockedYellow=%d)\n",
						 ln, lockedYellow, unlockedYellow);
			return 1;
		}
	}

	{
		auto pud = makeRgba(128, 128, 40, 90, 220);
		fillCircle(pud, 28.f, 32.f, 16.f, 250, 250, 250);
		fillEllipse(pud, 76.f, 82.f, 36.f, 20.f, 240, 210, 40);
		fillEllipse(pud, 62.f, 56.f, 13.f, 16.f, 40, 180, 70);
		fillEllipse(pud, 90.f, 54.f, 13.f, 16.f, 220, 50, 50);
		int visMinY = 128;
		int visMaxY = 0;
		for (int y = 0; y < 128; ++y) {
			for (int x = 0; x < 128; ++x) {
				const unsigned char* p = pud.rgba.data() + static_cast<size_t>((y * 128 + x) * 4);
				if (p[0] > 200 && p[1] > 170 && p[2] < 80) {
					visMinY = std::min(visMinY, y);
					visMaxY = std::max(visMaxY, y);
				}
			}
		}
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 5;
		s.keepBackground = true;
		s.completeUnder = true;
		rigkit::trace::TraceStack stack;
		const int n = rigkit::trace::runStack(pud, s, stack, 0.f, 0.f, 128.f, 128.f);
		int fields = 0;
		int whites = 0;
		int yellows = 0;
		float yellowH = 0.f;
		for (const auto& plate : stack.plates) {
			if (plate.isField) {
				++fields;
			}
			if (whitish(plate.color) && hasKind(plate, rigkit::trace::ShapeKind::Ellipse)) {
				++whites;
			}
			if (yellowish(plate.color)) {
				++yellows;
				glm::vec2 mn{1e12f, 1e12f};
				glm::vec2 mx{-1e12f, -1e12f};
				for (const auto& shape : plate.shapes) {
					glm::vec2 smn, smx;
					pathBounds(shape.path, smn, smx);
					mn = glm::min(mn, smn);
					mx = glm::max(mx, smx);
				}
				if (mx.y > mn.y) {
					yellowH = mx.y - mn.y;
				}
			}
		}
		const float visH = static_cast<float>(visMaxY - visMinY) * (128.f / 127.f);
		std::printf("pudding: plates=%d field=%d whiteCircle=%d yellow=%d yH=%.1f visH=%.1f\n", n,
					fields, whites, yellows, yellowH, visH);
		if (n < 5 || fields != 1 || whites < 1 || yellows < 1 || yellowH + 1.f < visH * 1.08f) {
			std::fprintf(stderr, "trace_smoke: pudding stack failed\n");
			return 1;
		}
	}

	{
		auto hole = makeRgba(80, 80, 40, 90, 220);
		fillCircle(hole, 40.f, 40.f, 22.f, 250, 250, 250);
		fillCircle(hole, 40.f, 40.f, 8.f, 40, 90, 220);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(hole, s, stack, 0.f, 0.f, 80.f, 80.f);
		int even = 0;
		int inkPlates = 0;
		int closes = 0;
		for (const auto& plate : stack.plates) {
			if (plate.isField) {
				continue;
			}
			++inkPlates;
			for (const auto& shape : plate.shapes) {
				if (shape.evenOdd) {
					++even;
				}
				int lines = 0;
				int cubics = 0;
				countCmds(shape.path, lines, cubics, closes);
			}
		}
		std::printf("hole: plates=%d ink=%d evenOdd=%d closes=%d\n",
					static_cast<int>(stack.plates.size()), inkPlates, even, closes);
		if (inkPlates != 1 || even < 1 || closes < 2 || inkPlates > 3) {
			std::fprintf(stderr, "trace_smoke: hole was not one EvenOdd plate\n");
			return 1;
		}
	}

	{
		auto u = makeRgba(96, 96, 245, 240, 230);
		const float half = 6.f;
		auto onU = [&](float x, float y) {
			const float left = std::hypot(x - 28.f, 0.f);
			const bool barL = x >= 28.f - half && x <= 28.f + half && y >= 36.f && y <= 78.f;
			const bool barR = x >= 68.f - half && x <= 68.f + half && y >= 36.f && y <= 78.f;
			const float dx = x - 48.f;
			const float dy = y - 36.f;
			const float rad = std::hypot(dx, dy);
			const bool arch = dy <= 0.f && std::abs(rad - 20.f) <= half;
			return barL || barR || arch;
		};
		for (int y = 0; y < 96; ++y) {
			for (int x = 0; x < 96; ++x) {
				if (onU(static_cast<float>(x) + 0.5f, static_cast<float>(y) + 0.5f)) {
					put(u, x, y, 230, 80, 150);
				}
			}
		}
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = true;
		s.preferStroke = true;
		rigkit::trace::TraceStack stroked;
		rigkit::trace::runStack(u, s, stroked, 0.f, 0.f, 96.f, 96.f);
		int strokes = 0;
		for (const auto& plate : stroked.plates) {
			for (const auto& shape : plate.shapes) {
				if (shape.stroked && shape.strokeWidth > 1.f) {
					++strokes;
				}
			}
		}
		std::printf("U stroke: plates=%d stroked=%d\n", static_cast<int>(stroked.plates.size()),
					strokes);
		if (strokes < 1) {
			std::fprintf(stderr, "trace_smoke: preferStroke U was not a centerline\n");
			return 1;
		}
		s.preferStroke = false;
		rigkit::trace::TraceStack filled;
		rigkit::trace::runStack(u, s, filled, 0.f, 0.f, 96.f, 96.f);
		int ink = 0;
		int ribbon = 0;
		for (const auto& plate : filled.plates) {
			if (!plate.isField && !plate.empty()) {
				++ink;
			}
			for (const auto& shape : plate.shapes) {
				if (shape.kind == rigkit::trace::ShapeKind::Stroke && shape.stroked) {
					++ribbon;
				}
			}
		}
		if (ink < 1 || ribbon < 1) {
			std::fprintf(stderr, "trace_smoke: U without preferStroke was not a Stroke\n");
			return 1;
		}
	}

	{
		auto hatch = makeRgba(64, 64, 40, 90, 220);
		fillRect(hatch, 10, 10, 54, 54, 230, 120, 40);
		for (int y = 12; y < 52; y += 3) {
			for (int x = 12; x < 52; ++x) {
				put(hatch, x, y, 40, 90, 220);
			}
		}
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = true;
		s.hatchAsFill = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(hatch, s, stack, 0.f, 0.f, 64.f, 64.f);
		int ink = 0;
		int hatched = 0;
		for (const auto& plate : stack.plates) {
			if (plate.isField) {
				continue;
			}
			++ink;
			if (plate.fillStyle >= 0) {
				++hatched;
			}
		}
		std::printf("hatch: plates=%d ink=%d fillStyle=%d\n", static_cast<int>(stack.plates.size()),
					ink, hatched);
		if (ink > 4) {
			std::fprintf(stderr, "trace_smoke: hatch exploded into %d plates\n", ink);
			return 1;
		}
	}

	{
		auto mound = makeRgba(96, 96, 40, 90, 220);
		fillCircle(mound, 48.f, 48.f, 28.f, 240, 210, 40);
		fillCircle(mound, 38.f, 40.f, 11.f, 250, 250, 250);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 3;
		s.keepBackground = true;
		s.completeUnder = false;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(mound, s, stack, 0.f, 0.f, 96.f, 96.f);
		int whiteI = -1;
		int yellowI = -1;
		for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
			const auto& plate = stack.plates[static_cast<size_t>(i)];
			if (plate.isField) {
				continue;
			}
			if (whitish(plate.color)) {
				whiteI = i;
			}
			if (yellowish(plate.color)) {
				yellowI = i;
			}
		}
		if (whiteI < 0 || yellowI < 0 || yellowI >= whiteI) {
			std::fprintf(stderr, "trace_smoke: tag mound missing yellow-under-white\n");
			return 1;
		}
		if (!rigkit::trace::applyShapeKind(stack, whiteI, 0, rigkit::trace::ShapeKind::Ellipse)) {
			std::fprintf(stderr, "trace_smoke: applyShapeKind Ellipse failed\n");
			return 1;
		}
		const auto* tagged = firstShape(stack.plates[static_cast<size_t>(whiteI)]);
		if (!tagged || tagged->kind != rigkit::trace::ShapeKind::Ellipse) {
			std::fprintf(stderr, "trace_smoke: tagged shape was not an ellipse\n");
			return 1;
		}
		const float wr = tagged->radius;
		if (wr < 9.f || wr > 13.f) {
			std::fprintf(stderr, "trace_smoke: tagged circle radius %.2f (want ~11)\n", wr);
			return 1;
		}
		const glm::vec2 c = tagged->center;
		if (rigkit::trace::hitPlate(stack, c.x, c.y) != whiteI) {
			std::fprintf(stderr, "trace_smoke: hitPlate missed tagged circle\n");
			return 1;
		}
		stack.plates[static_cast<size_t>(whiteI)].included = false;
		if (rigkit::trace::hitPlate(stack, c.x, c.y) != yellowI) {
			std::fprintf(stderr, "trace_smoke: stacked circle did not complete yellow under\n");
			return 1;
		}
		stack.plates[static_cast<size_t>(whiteI)].included = true;
		rigkit::trace::TraceStack again;
		rigkit::trace::runStack(mound, s, again, 0.f, 0.f, 96.f, 96.f, nullptr, &stack);
		int againWhite = 0;
		for (const auto& plate : again.plates) {
			if (whitish(plate.color) && hasKind(plate, rigkit::trace::ShapeKind::Ellipse)) {
				++againWhite;
			}
		}
		if (againWhite < 1) {
			std::fprintf(stderr, "trace_smoke: reserved circle missing\n");
			return 1;
		}
		std::printf("tag circle: white=%d yellow=%d r=%.1f\n", whiteI, yellowI,
					firstShape(stack.plates[static_cast<size_t>(whiteI)])->radius);
	}

	{
		auto card = makeRgba(80, 80, 40, 90, 220);
		fillRoundRect(card, 12.f, 14.f, 68.f, 66.f, 10.f, 240, 210, 40);
		fillCircle(card, 28.f, 28.f, 7.f, 250, 250, 250);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 3;
		s.keepBackground = true;
		s.completeUnder = false;
		s.squareFill = 0.75f;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(card, s, stack, 0.f, 0.f, 80.f, 80.f);
		int yellowI = -1;
		int whiteI = -1;
		for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
			const auto& plate = stack.plates[static_cast<size_t>(i)];
			if (plate.isField) {
				continue;
			}
			if (yellowish(plate.color)) {
				yellowI = i;
			}
			if (whitish(plate.color)) {
				whiteI = i;
			}
		}
		if (yellowI < 0) {
			std::fprintf(stderr, "trace_smoke: round-rect card missing yellow\n");
			return 1;
		}
		if (!rigkit::trace::applyShapeKind(stack, yellowI, 0, rigkit::trace::ShapeKind::Rect, -1.f,
										   true)) {
			std::fprintf(stderr, "trace_smoke: applyShapeKind Rect failed\n");
			return 1;
		}
		const auto* y = firstShape(stack.plates[static_cast<size_t>(yellowI)]);
		if (!y || y->kind != rigkit::trace::ShapeKind::Rect || y->cornerRadius < 4.f) {
			std::fprintf(stderr, "trace_smoke: round square radius %.2f\n",
						 y ? y->cornerRadius : -1.f);
			return 1;
		}
		if (!rigkit::trace::setShapeCornerRadius(stack, yellowI, 0, 8.f) ||
			!firstShape(stack.plates[static_cast<size_t>(yellowI)]) ||
			std::abs(firstShape(stack.plates[static_cast<size_t>(yellowI)])->cornerRadius - 8.f) >
				0.05f) {
			std::fprintf(stderr, "trace_smoke: corner override failed\n");
			return 1;
		}
		if (whiteI >= 0) {
			const auto* w = firstShape(stack.plates[static_cast<size_t>(whiteI)]);
			const glm::vec2 c = (w && w->center.x > 1.f) ? w->center : glm::vec2{28.f, 28.f};
			stack.plates[static_cast<size_t>(whiteI)].included = false;
			if (rigkit::trace::hitPlate(stack, c.x, c.y) != yellowI) {
				std::fprintf(stderr, "trace_smoke: round square missed neighbor bite\n");
				return 1;
			}
		}
		std::printf("tag roundrect: yellow=%d r=%.1f\n", yellowI,
					firstShape(stack.plates[static_cast<size_t>(yellowI)])->cornerRadius);
	}

	{
		auto rim = makeRgba(80, 80, 40, 90, 220);
		fillCircle(rim, 40.f, 40.f, 18.f, 250, 250, 250);
		fillCircle(rim, 40.f, 40.f, 14.f, 20, 20, 20);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 3;
		s.keepBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(rim, s, stack, 0.f, 0.f, 80.f, 80.f);
		int strokes = 0;
		int cubics = 0;
		for (const auto& plate : stack.plates) {
			for (const auto& shape : plate.shapes) {
				int lines = 0;
				int pc = 0;
				int closes = 0;
				countCmds(shape.path, lines, pc, closes);
				std::printf("  rim shape kind=%d evenOdd=%d stroked=%d r=%.1f sw=%.1f rgb=%.2f "
							"%.2f %.2f cubics=%d\n",
							static_cast<int>(shape.kind), static_cast<int>(shape.evenOdd),
							static_cast<int>(shape.stroked), shape.radius, shape.strokeWidth,
							plate.color.r, plate.color.g, plate.color.b, pc);
				if (shape.stroked) {
					++strokes;
					cubics += pc;
				}
			}
		}
		std::printf("white rim: strokes=%d cubics=%d\n", strokes, cubics);
		if (strokes < 1 || cubics < 4) {
			std::fprintf(stderr, "trace_smoke: white rim was not an editable circular stroke\n");
			return 1;
		}
	}

	{
		auto bar = makeRgba(80, 40, 255, 255, 255);
		fillRect(bar, 8, 16, 72, 24, 20, 20, 20);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = false;
		s.dropBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(bar, s, stack, 0.f, 0.f, 80.f, 40.f);
		bool line = false;
		for (const auto& plate : stack.plates) {
			line = line || hasKind(plate, rigkit::trace::ShapeKind::Line);
		}
		std::printf("skinny bar: line=%d\n", static_cast<int>(line));
		if (!line) {
			std::fprintf(stderr, "trace_smoke: skinny bar was not a Line\n");
			return 1;
		}
	}

	{
		auto tri = makeRgba(64, 64, 255, 255, 255);
		for (int y = 10; y < 54; ++y) {
			const float t = static_cast<float>(y - 10) / 44.f;
			const int half = static_cast<int>(2.f + t * 22.f);
			for (int x = 32 - half; x <= 32 + half; ++x) {
				put(tri, x, y, 20, 20, 20);
			}
		}
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = false;
		s.dropBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(tri, s, stack, 0.f, 0.f, 64.f, 64.f);
		bool poly = false;
		for (const auto& plate : stack.plates) {
			for (const auto& shape : plate.shapes) {
				if (shape.kind == rigkit::trace::ShapeKind::Polygon &&
					(shape.family == rigkit::trace::PolyFamily::Triangle ||
					 shape.family == rigkit::trace::PolyFamily::RightTriangle ||
					 shape.sides == 3)) {
					poly = true;
				}
			}
		}
		std::printf("triangle: poly=%d\n", static_cast<int>(poly));
		if (!poly) {
			for (const auto& plate : stack.plates) {
				for (const auto& shape : plate.shapes) {
					std::fprintf(stderr, "  triangle kind=%s family=%s sides=%d\n",
								 rigkit::trace::shapeKindName(shape.kind),
								 rigkit::trace::polyFamilyName(shape.family), shape.sides);
				}
			}
			std::fprintf(stderr, "trace_smoke: triangle was not a Polygon\n");
			return 1;
		}
	}

	{
		auto dia = makeRgba(64, 64, 255, 255, 255);
		for (int y = 8; y < 56; ++y) {
			const int half = 24 - std::abs(y - 32);
			for (int x = 32 - half; x <= 32 + half; ++x) {
				put(dia, x, y, 20, 20, 20);
			}
		}
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = false;
		s.dropBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(dia, s, stack, 0.f, 0.f, 64.f, 64.f);
		bool rhomb = false;
		for (const auto& plate : stack.plates) {
			for (const auto& shape : plate.shapes) {
				if (shape.kind == rigkit::trace::ShapeKind::Line ||
					(shape.kind == rigkit::trace::ShapeKind::Polygon &&
					 (shape.family == rigkit::trace::PolyFamily::Rhombus ||
					  shape.family == rigkit::trace::PolyFamily::Kite || shape.sides == 4))) {
					rhomb = true;
				}
			}
		}
		std::printf("rhombus: poly=%d\n", static_cast<int>(rhomb));
		if (!rhomb) {
			for (const auto& plate : stack.plates) {
				for (const auto& shape : plate.shapes) {
					std::fprintf(stderr, "  rhombus kind=%s family=%s sides=%d\n",
								 rigkit::trace::shapeKindName(shape.kind),
								 rigkit::trace::polyFamilyName(shape.family), shape.sides);
				}
			}
			std::fprintf(stderr, "trace_smoke: diamond was not a Polygon\n");
			return 1;
		}
	}

	{
		auto half = makeRgba(80, 80, 255, 255, 255);
		for (int y = 0; y < 80; ++y) {
			for (int x = 0; x < 80; ++x) {
				const float dx = static_cast<float>(x) + 0.5f - 40.f;
				const float dy = static_cast<float>(y) + 0.5f - 40.f;
				if (dx * dx + dy * dy <= 22.f * 22.f && dy >= 0.f) {
					put(half, x, y, 20, 20, 20);
				}
			}
		}
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = false;
		s.dropBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(half, s, stack, 0.f, 0.f, 80.f, 80.f);
		bool arc = false;
		for (const auto& plate : stack.plates) {
			arc = arc || hasKind(plate, rigkit::trace::ShapeKind::Arc);
		}
		std::printf("half-disk: arc=%d\n", static_cast<int>(arc));
		if (!arc) {
			for (const auto& plate : stack.plates) {
				for (const auto& shape : plate.shapes) {
					std::fprintf(stderr, "  half-disk kind=%s r=%.1f r2=%.1f\n",
								 rigkit::trace::shapeKindName(shape.kind), shape.radius,
								 shape.radius2);
				}
			}
			std::fprintf(stderr, "trace_smoke: half-disk was not an Arc\n");
			return 1;
		}
	}

	{
		auto donut = makeRgba(80, 80, 40, 90, 220);
		fillCircle(donut, 40.f, 40.f, 24.f, 250, 250, 250);
		fillCircle(donut, 40.f, 40.f, 8.f, 40, 90, 220);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(donut, s, stack, 0.f, 0.f, 80.f, 80.f);
		bool ring = false;
		for (const auto& plate : stack.plates) {
			ring = ring || hasKind(plate, rigkit::trace::ShapeKind::Ring);
		}
		std::printf("donut: ring=%d\n", static_cast<int>(ring));
		if (!ring) {
			for (const auto& plate : stack.plates) {
				for (const auto& shape : plate.shapes) {
					std::fprintf(stderr, "  donut kind=%s evenOdd=%d r=%.1f r2=%.1f\n",
								 rigkit::trace::shapeKindName(shape.kind), shape.evenOdd,
								 shape.radius, shape.radius2);
				}
			}
			std::fprintf(stderr, "trace_smoke: concentric donut was not a Ring\n");
			return 1;
		}
	}

	{
		auto oval = makeRgba(80, 50, 255, 255, 255);
		fillEllipse(oval, 40.f, 25.f, 28.f, 14.f, 20, 20, 20);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = false;
		s.dropBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(oval, s, stack, 0.f, 0.f, 80.f, 50.f);
		bool ell = false;
		for (const auto& plate : stack.plates) {
			for (const auto& shape : plate.shapes) {
				if (shape.kind == rigkit::trace::ShapeKind::Ellipse &&
					std::abs(shape.radius - shape.radius2) > 2.f) {
					ell = true;
				}
			}
		}
		std::printf("oval: ellipse=%d\n", static_cast<int>(ell));
		if (!ell) {
			for (const auto& plate : stack.plates) {
				for (const auto& shape : plate.shapes) {
					std::fprintf(stderr, "  oval kind=%s r=%.1f r2=%.1f\n",
								 rigkit::trace::shapeKindName(shape.kind), shape.radius,
								 shape.radius2);
				}
			}
			std::fprintf(stderr, "trace_smoke: oval was not an Ellipse\n");
			return 1;
		}
	}

	{
		auto blob = makeRgba(96, 64, 255, 255, 255);
		fillCircle(blob, 34.f, 32.f, 22.f, 20, 20, 20);
		fillCircle(blob, 62.f, 32.f, 22.f, 20, 20, 20);
		auto s = classifyOn();
		s.hueDetect = false;
		s.inkCount = 2;
		s.keepBackground = false;
		s.dropBackground = true;
		rigkit::trace::TraceStack stack;
		rigkit::trace::runStack(blob, s, stack, 0.f, 0.f, 96.f, 64.f);
		int pathI = -1;
		int shapeI = -1;
		int leftoverCubics = 0;
		for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
			const auto& plate = stack.plates[static_cast<size_t>(i)];
			if (plate.isField) {
				continue;
			}
			for (int j = 0; j < static_cast<int>(plate.shapes.size()); ++j) {
				const auto& shape = plate.shapes[static_cast<size_t>(j)];
				int cubics = 0;
				for (const auto& cmd : shape.path.commands) {
					if (cmd.type == rigkit::ecs::CPath::Cmd::CubicTo) {
						++cubics;
					}
				}
				std::printf("  leftover plate %d kind=%s cubics=%d cmds=%d\n", i,
							rigkit::trace::shapeKindName(shape.kind), cubics,
							static_cast<int>(shape.path.commands.size()));
				if (pathI < 0) {
					pathI = i;
					shapeI = j;
					leftoverCubics = cubics;
				}
				if (shape.kind == rigkit::trace::ShapeKind::Path && cubics > leftoverCubics) {
					pathI = i;
					shapeI = j;
					leftoverCubics = cubics;
				}
			}
		}
		if (pathI < 0 || leftoverCubics < 4) {
			std::fprintf(stderr, "trace_smoke: leftover Path was not Potrace cubics\n");
			return 1;
		}
		if (!rigkit::trace::applyShapeKind(stack, pathI, shapeI, rigkit::trace::ShapeKind::Path)) {
			std::fprintf(stderr, "trace_smoke: Path promotion apply failed\n");
			return 1;
		}
		const auto& promoted =
			stack.plates[static_cast<size_t>(pathI)].shapes[static_cast<size_t>(shapeI)];
		int promotedCubics = 0;
		for (const auto& cmd : promoted.path.commands) {
			if (cmd.type == rigkit::ecs::CPath::Cmd::CubicTo) {
				++promotedCubics;
			}
		}
		std::printf("path promote: leftoverCubics=%d promotedCubics=%d kind=%s\n", leftoverCubics,
					promotedCubics, rigkit::trace::shapeKindName(promoted.kind));
		if (promoted.kind != rigkit::trace::ShapeKind::Path || promotedCubics < 4) {
			std::fprintf(stderr, "trace_smoke: Path promotion lost Potrace cubics\n");
			return 1;
		}
	}

	{
		// Screenshot scene: blue field, green peanut, 4 pinks, 2 yellow rects,
		// 2 black circles overlapping the left edge of each yellow.
		constexpr int kW = 192;
		constexpr int kH = 128;
		auto scene = makeRgba(kW, kH, 40, 90, 220);
		fillCircle(scene, 56.f, 64.f, 42.f, 70, 180, 80);
		fillCircle(scene, 136.f, 64.f, 42.f, 70, 180, 80);
		fillCircle(scene, 40.f, 32.f, 7.f, 230, 160, 170);
		fillCircle(scene, 152.f, 32.f, 7.f, 230, 160, 170);
		fillCircle(scene, 40.f, 96.f, 7.f, 230, 160, 170);
		fillCircle(scene, 152.f, 96.f, 7.f, 230, 160, 170);
		fillRect(scene, 58, 56, 78, 76, 240, 210, 40);
		fillRect(scene, 114, 56, 134, 76, 240, 210, 40);
		fillCircle(scene, 58.f, 66.f, 7.f, 20, 20, 20);
		fillCircle(scene, 114.f, 66.f, 7.f, 20, 20, 20);

		const glm::vec2 leftYellow{68.f, 66.f};
		const glm::vec2 rightYellow{124.f, 66.f};

		rigkit::trace::TraceSettings s;
		s.hueDetect = false;
		s.inkCount = 5;
		s.keepBackground = true;
		s.completeUnder = false;
		s.hatchAsFill = true;
		s.despeckleArea = 8.f;
		rigkit::trace::TraceStack stack;
		const int n = rigkit::trace::runStack(scene, s, stack, 0.f, 0.f, static_cast<float>(kW),
											  static_cast<float>(kH));
		int yellowI = -1;
		int yellowShapes = 0;
		int greens = 0;
		int pinks = 0;
		int blacks = 0;
		for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
			const auto& plate = stack.plates[static_cast<size_t>(i)];
			std::printf("  peanut plate %d %s shapes=%d rgb=%.2f %.2f %.2f field=%d\n", i,
						rigkit::trace::plateInkName(plate).c_str(),
						static_cast<int>(plate.shapes.size()), plate.color.r, plate.color.g,
						plate.color.b, static_cast<int>(plate.isField));
			for (const auto& shape : plate.shapes) {
				int moves = 0;
				for (const auto& c : shape.path.commands) {
					if (c.type == rigkit::ecs::CPath::Cmd::MoveTo) {
						++moves;
					}
				}
				std::printf("    kind=%s evenOdd=%d stroked=%d cmds=%d rings=%d\n",
							rigkit::trace::shapeKindName(shape.kind),
							static_cast<int>(shape.evenOdd), static_cast<int>(shape.stroked),
							static_cast<int>(shape.path.commands.size()), moves);
			}
			if (yellowish(plate.color)) {
				yellowI = i;
				yellowShapes = static_cast<int>(plate.shapes.size());
			}
			if (greenish(plate.color)) {
				++greens;
			}
			if (pinkish(plate.color)) {
				++pinks;
			}
			if (blackish(plate.color) && !plate.isField) {
				++blacks;
			}
		}
		const int hitL = rigkit::trace::hitPlate(stack, leftYellow.x, leftYellow.y);
		const int hitR = rigkit::trace::hitPlate(stack, rightYellow.x, rightYellow.y);
		const float cover =
			coverageAgree(scene, stack, static_cast<float>(kW), static_cast<float>(kH));
		std::printf("peanut: plates=%d yellowShapes=%d hitL=%d hitR=%d cover=%.3f green=%d pink=%d "
					"black=%d\n",
					n, yellowShapes, hitL, hitR, cover, greens, pinks, blacks);
		int greenEven = 0;
		for (const auto& plate : stack.plates) {
			if (greenish(plate.color)) {
				for (const auto& shape : plate.shapes) {
					if (shape.evenOdd) {
						++greenEven;
					}
				}
			}
		}
		const bool yellowHits =
			yellowI >= 0 && hitL == yellowI && hitR == yellowI && yellowShapes >= 2;
		if (!yellowHits || cover < 0.93f || greenEven != 0) {
			std::fprintf(stderr, "trace_smoke: peanut islands or coverage failed (evenOdd=%d)\n",
						 greenEven);
			return 1;
		}
	}

	if (argc > 1) {
		rigkit::pixel::Raster src;
		if (!rigkit::image::load(argv[1], src)) {
			std::fprintf(stderr, "trace_smoke: load failed %s\n", argv[1]);
			return 1;
		}
		rigkit::trace::TraceSettings s;
		s.keepBackground = true;
		s.completeUnder = false;
		s.hatchAsFill = true;
		rigkit::trace::TraceStack stack;
		const float dw = static_cast<float>(src.width);
		const float dh = static_cast<float>(src.height);
		const int n = rigkit::trace::runStack(src, s, stack, 0.f, 0.f, dw, dh);
		int yellowShapes = 0;
		int greenEven = 0;
		for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
			const auto& plate = stack.plates[static_cast<size_t>(i)];
			std::printf("  file plate %d %s shapes=%d rgb=%.2f %.2f %.2f field=%d\n", i,
						rigkit::trace::plateInkName(plate).c_str(),
						static_cast<int>(plate.shapes.size()), plate.color.r, plate.color.g,
						plate.color.b, static_cast<int>(plate.isField));
			for (const auto& shape : plate.shapes) {
				std::printf(
					"    kind=%s evenOdd=%d cmds=%d\n", rigkit::trace::shapeKindName(shape.kind),
					static_cast<int>(shape.evenOdd), static_cast<int>(shape.path.commands.size()));
				if (yellowish(plate.color)) {
					++yellowShapes;
				}
				if (greenish(plate.color) && shape.evenOdd) {
					++greenEven;
				}
			}
		}
		const float cover = coverageAgree(src, stack, dw, dh);
		std::printf("file: %s plates=%d yellowShapes=%d cover=%.3f greenEven=%d\n", argv[1], n,
					yellowShapes, cover, greenEven);
		if (yellowShapes < 2 || greenEven != 0 || cover < 0.85f) {
			std::fprintf(stderr, "trace_smoke: file means test failed\n");
			return 1;
		}
	}

	return 0;
}

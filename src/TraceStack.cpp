#include "Trace.h"
#include "TraceInternal.h"

#include "core/util/Progress.h"
#include "ecs/MEcs.h"
#include "CPlotLayer.h"
#include "PathFitOps.h"

#include <glm/glm.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <string>
#include <utility>
#include <vector>

namespace rigkit {
namespace trace {
namespace {

bool cancelled(Progress* progress) {
	return progress && progress->cancelRequested();
}

void tickProgress(Progress* progress, const char* label, float t) {
	if (progress) {
		progress->tick(label, t);
	}
}

void completeOccupiedHoles(TraceStack& stack, bool promoteCircular) {
	for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
		TracePlate& plate = stack.plates[static_cast<size_t>(i)];
		if (!plate.included || plate.isField) {
			continue;
		}
		for (auto& shape : plate.shapes) {
			if (shape.stroked || !shape.evenOdd) {
				continue;
			}
			const auto contours = detail::shapeContours(shape);
			if (contours.size() < 2) {
				continue;
			}
			int outer = 0;
			float bestA = -1.f;
			for (int c = 0; c < static_cast<int>(contours.size()); ++c) {
				const float a = detail::shoelace(contours[static_cast<size_t>(c)]);
				if (a > bestA) {
					bestA = a;
					outer = c;
				}
			}
			// Drop only holes a later filled ink sits in. Largest ring is the outer
			// - flatten order is not a contract.
			std::vector<uint8_t> occupied(contours.size(), 0);
			bool any = false;
			for (int h = 0; h < static_cast<int>(contours.size()); ++h) {
				if (h == outer) {
					continue;
				}
				const auto& hole = contours[static_cast<size_t>(h)];
				if (hole.size() < 3) {
					occupied[static_cast<size_t>(h)] = 1;
					any = true;
					continue;
				}
				const float holeA = detail::shoelace(hole);
				const float holeP = detail::perimeter(hole);
				const float holeCirc = (4.f * 3.14159265f * holeA) / (holeP * holeP + 1e-6f);
				if (!detail::loopInside(hole, contours[static_cast<size_t>(outer)]) ||
					holeCirc < 0.40f || holeA < 0.04f * bestA) {
					occupied[static_cast<size_t>(h)] = 1;
					any = true;
					continue;
				}
				const glm::vec2 mid = detail::contourCentroid(hole);
				for (int j = i + 1; j < static_cast<int>(stack.plates.size()); ++j) {
					const TracePlate& later = stack.plates[static_cast<size_t>(j)];
					if (!later.included || later.isField || later.empty()) {
						continue;
					}
					if (detail::plateContainsMm(later, mid)) {
						occupied[static_cast<size_t>(h)] = 1;
						any = true;
						break;
					}
					for (const auto& laterShape : later.shapes) {
						if (laterShape.stroked) {
							continue;
						}
						const glm::vec2 seed = detail::primitiveSeed(laterShape);
						if (detail::pointInPoly(seed, hole) ||
							detail::shapeContainsMm(laterShape, mid)) {
							occupied[static_cast<size_t>(h)] = 1;
							any = true;
							break;
						}
					}
					if (occupied[static_cast<size_t>(h)]) {
						break;
					}
				}
			}
			if (!any) {
				continue;
			}
			const int hole0 = outer == 0 ? 1 : 0;
			if (promoteCircular && contours.size() == 2 && occupied[static_cast<size_t>(hole0)] &&
				detail::applyCircularStrokeMm(shape, contours[static_cast<size_t>(outer)],
											  contours[static_cast<size_t>(hole0)])) {
				continue;
			}
			if (promoteCircular && shape.kind == ShapeKind::Ring && contours.size() == 2 &&
				occupied[static_cast<size_t>(hole0)]) {
				shape.kind = ShapeKind::Ellipse;
				shape.radius2 = shape.radius;
				shape.evenOdd = 0;
				shape.stroked = 0;
				shape.path = detail::ellipsePathMm(shape.center, shape.radius, shape.radius);
				continue;
			}
			std::vector<std::vector<glm::vec2>> rings;
			rings.push_back(contours[static_cast<size_t>(outer)]);
			for (int h = 0; h < static_cast<int>(contours.size()); ++h) {
				if (h != outer && !occupied[static_cast<size_t>(h)]) {
					rings.push_back(contours[static_cast<size_t>(h)]);
				}
			}
			shape.kind = ShapeKind::Path;
			shape.evenOdd = rings.size() > 1 ? 1 : 0;
			const auto parts = detail::splitSubpaths(shape.path);
			if (parts.size() == contours.size() && outer >= 0 &&
				outer < static_cast<int>(parts.size())) {
				ecs::CPath kept = parts[static_cast<size_t>(outer)];
				for (int h = 0; h < static_cast<int>(contours.size()); ++h) {
					if (h != outer && !occupied[static_cast<size_t>(h)] &&
						h < static_cast<int>(parts.size())) {
						detail::appendPath(kept, parts[static_cast<size_t>(h)]);
					}
				}
				if (!kept.empty()) {
					shape.path = std::move(kept);
					continue;
				}
			}
			if (!rings.empty() && !rings[0].empty()) {
				glm::vec2 mn = rings[0][0];
				glm::vec2 mx = rings[0][0];
				for (const auto& ring : rings) {
					for (const auto& p : ring) {
						mn = glm::min(mn, p);
						mx = glm::max(mx, p);
					}
				}
				mn -= glm::vec2{2.f, 2.f};
				mx += glm::vec2{2.f, 2.f};
				const float spanX = std::max(4.f, mx.x - mn.x);
				const float spanY = std::max(4.f, mx.y - mn.y);
				const float scale = 384.f / std::max(spanX, spanY);
				const int gw = std::max(8, static_cast<int>(std::ceil(spanX * scale)));
				const int gh = std::max(8, static_cast<int>(std::ceil(spanY * scale)));
				std::vector<uint8_t> mask(static_cast<size_t>(gw * gh), 0);
				for (int y = 0; y < gh; ++y) {
					for (int x = 0; x < gw; ++x) {
						const glm::vec2 q{
							mn.x + (static_cast<float>(x) + 0.5f) * spanX / static_cast<float>(gw),
							mn.y + (static_cast<float>(y) + 0.5f) * spanY / static_cast<float>(gh)};
						int wind = 0;
						for (const auto& ring : rings) {
							if (detail::pointInPoly(q, ring)) {
								++wind;
							}
						}
						if ((wind & 1) != 0) {
							mask[static_cast<size_t>(y * gw + x)] = 1;
						}
					}
				}
				detail::Work work;
				work.w = gw;
				work.h = gh;
				work.drawX = mn.x;
				work.drawY = mn.y;
				work.drawW = spanX;
				work.drawH = spanY;
				TraceSettings ps;
				ps.despeckleArea = 2.f;
				TraceShape tmp = shape;
				if (detail::potraceFgToShape(mask, ps, work, tmp)) {
					shape.path = std::move(tmp.path);
					shape.evenOdd = tmp.evenOdd;
					continue;
				}
			}
			ecs::CPath rebuilt;
			if (rings.size() == 1) {
				rebuilt = detail::polyPath(rings[0]);
			} else {
				rebuilt = pathEdit::fitRingsToPath(rings, 1.2f);
			}
			if (rebuilt.empty()) {
				rebuilt = detail::polyPath(rings[0]);
				for (size_t h = 1; h < rings.size(); ++h) {
					const ecs::CPath ringPath = detail::polyPath(rings[h]);
					rebuilt.commands.insert(rebuilt.commands.end(), ringPath.commands.begin(),
											ringPath.commands.end());
				}
			}
			shape.path = std::move(rebuilt);
		}
	}
}

void stampShapeOnWork(const TraceShape& shape, const detail::Work& img,
					  std::vector<uint8_t>& mask) {
	if (shape.kind == ShapeKind::Ellipse && shape.radius > 0.f) {
		const glm::vec2 c = img.toPx(shape.center.x, shape.center.y);
		const float rx = shape.radius *
						 (static_cast<float>(std::max(1, img.w - 1)) / std::max(1e-6f, img.drawW));
		const float ry = (shape.radius2 > 0.f ? shape.radius2 : shape.radius) *
						 (static_cast<float>(std::max(1, img.w - 1)) / std::max(1e-6f, img.drawW));
		const int x0 = std::max(0, static_cast<int>(c.x - rx - 1.f));
		const int y0 = std::max(0, static_cast<int>(c.y - ry - 1.f));
		const int x1 = std::min(img.w, static_cast<int>(c.x + rx + 2.f));
		const int y1 = std::min(img.h, static_cast<int>(c.y + ry + 2.f));
		for (int y = y0; y < y1; ++y) {
			for (int x = x0; x < x1; ++x) {
				const float dx = (static_cast<float>(x) + 0.5f - c.x) / std::max(1e-4f, rx);
				const float dy = (static_cast<float>(y) + 0.5f - c.y) / std::max(1e-4f, ry);
				if (dx * dx + dy * dy <= 1.f) {
					mask[static_cast<size_t>(y * img.w + x)] = 1;
				}
			}
		}
		return;
	}
	if (shape.kind == ShapeKind::Rect) {
		const glm::vec2 mn = glm::min(shape.rectMin, shape.rectMax);
		const glm::vec2 mx = glm::max(shape.rectMin, shape.rectMax);
		if (shape.cornerRadius > 1e-4f) {
			for (int y = 0; y < img.h; ++y) {
				for (int x = 0; x < img.w; ++x) {
					if (detail::pointInRoundRect(
							img.toMm(static_cast<float>(x) + 0.5f, static_cast<float>(y) + 0.5f),
							mn, mx, shape.cornerRadius)) {
						mask[static_cast<size_t>(y * img.w + x)] = 1;
					}
				}
			}
			return;
		}
	}
	if (shape.kind == ShapeKind::Rect) {
		const glm::vec2 a = img.toPx(shape.rectMin.x, shape.rectMin.y);
		const glm::vec2 b = img.toPx(shape.rectMax.x, shape.rectMax.y);
		const int x0 = std::max(0, static_cast<int>(std::floor(std::min(a.x, b.x))));
		const int y0 = std::max(0, static_cast<int>(std::floor(std::min(a.y, b.y))));
		const int x1 = std::min(img.w, static_cast<int>(std::ceil(std::max(a.x, b.x))));
		const int y1 = std::min(img.h, static_cast<int>(std::ceil(std::max(a.y, b.y))));
		if (x1 > x0 && y1 > y0) {
			for (int y = y0; y < y1; ++y) {
				for (int x = x0; x < x1; ++x) {
					mask[static_cast<size_t>(y * img.w + x)] = 1;
				}
			}
			return;
		}
	}
	const auto contours = detail::shapeContours(shape);
	if (contours.empty()) {
		return;
	}
	const bool evenOdd = shape.evenOdd != 0;
	for (int y = 0; y < img.h; ++y) {
		for (int x = 0; x < img.w; ++x) {
			if (detail::pointInContours(
					img.toMm(static_cast<float>(x) + 0.5f, static_cast<float>(y) + 0.5f), contours,
					evenOdd)) {
				mask[static_cast<size_t>(y * img.w + x)] = 1;
			}
		}
	}
}

void stampPlateOnWork(const TracePlate& plate, const detail::Work& img,
					  std::vector<uint8_t>& mask) {
	const int nPx = img.w * img.h;
	mask.assign(static_cast<size_t>(nPx), 0);
	if (nPx < 1) {
		return;
	}
	for (const auto& shape : plate.shapes) {
		stampShapeOnWork(shape, img, mask);
	}
}

void collectLockedUnder(const TraceStack& kept, const detail::Work& img,
						const std::vector<uint8_t>& labels, int nLab, int field,
						std::vector<std::vector<uint8_t>>& extra) {
	extra.assign(static_cast<size_t>(std::max(0, nLab)), {});
	if (nLab < 1 || img.w < 2 || img.h < 2) {
		return;
	}
	const int nPx = img.w * img.h;
	for (const auto& plate : kept.plates) {
		if (!plate.locked || !plate.included || plate.isField) {
			continue;
		}
		bool primitive = false;
		for (const auto& shape : plate.shapes) {
			if (detail::isPrimitive(shape)) {
				primitive = true;
				break;
			}
		}
		if (!primitive) {
			continue;
		}
		std::vector<uint8_t> mask;
		stampPlateOnWork(plate, img, mask);
		std::vector<int> touch(static_cast<size_t>(nLab), 0);
		for (int y = 0; y < img.h; ++y) {
			for (int x = 0; x < img.w; ++x) {
				if (mask[static_cast<size_t>(y * img.w + x)] == 0) {
					continue;
				}
				const int nbs[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
				for (const auto& nb : nbs) {
					const int nx = x + nb[0];
					const int ny = y + nb[1];
					if (nx < 0 || ny < 0 || nx >= img.w || ny >= img.h) {
						continue;
					}
					if (mask[static_cast<size_t>(ny * img.w + nx)] != 0) {
						continue;
					}
					const int lab = labels[static_cast<size_t>(ny * img.w + nx)];
					if (lab >= 0 && lab < nLab && lab != field) {
						++touch[static_cast<size_t>(lab)];
					}
				}
			}
		}
		int best = -1;
		int bestN = 0;
		for (int lab = 0; lab < nLab; ++lab) {
			if (touch[static_cast<size_t>(lab)] > bestN) {
				bestN = touch[static_cast<size_t>(lab)];
				best = lab;
			}
		}
		if (best < 0 || bestN < 6) {
			continue;
		}
		auto& dst = extra[static_cast<size_t>(best)];
		if (dst.empty()) {
			dst.assign(static_cast<size_t>(nPx), 0);
		}
		for (int i = 0; i < nPx; ++i) {
			if (mask[static_cast<size_t>(i)]) {
				dst[static_cast<size_t>(i)] = 1;
			}
		}
	}
}

int runStackWork(detail::Work img, TraceSettings s, TraceStack& stack, Progress* progress,
				 const TraceStack* reserved) {
	TraceStack kept;
	std::vector<glm::vec4> lockOff;
	bool haveLockedField = false;
	detail::collectLocked(reserved, kept, lockOff, haveLockedField);
	stack.clear();
	auto splice = [&]() {
		TraceStack fresh = std::move(stack);
		stack.plates = std::move(kept.plates);
		stack.plates.insert(stack.plates.end(), std::make_move_iterator(fresh.plates.begin()),
							std::make_move_iterator(fresh.plates.end()));
		detail::reassignZ(stack);
		return static_cast<int>(stack.plates.size());
	};
	if (img.w < 2 || img.h < 2) {
		return splice();
	}
	tickProgress(progress, "Filters", 0.12f);
	if (cancelled(progress)) {
		return splice();
	}
	if (s.invert) {
		for (size_t i = 0; i < img.rgba.size(); i += 4) {
			img.rgba[i] = static_cast<uint8_t>(255 - img.rgba[i]);
			img.rgba[i + 1] = static_cast<uint8_t>(255 - img.rgba[i + 1]);
			img.rgba[i + 2] = static_cast<uint8_t>(255 - img.rgba[i + 2]);
		}
	}
	detail::boxBlur(img, std::min(s.blurRadius, 4.f));
	detail::punchLockedOn(img, kept, s.satFloor);
	tickProgress(progress, "Select", 0.22f);
	if (cancelled(progress)) {
		return splice();
	}

	std::vector<uint8_t> labels;
	std::vector<glm::vec4> colors;
	const int want = std::clamp(s.inkCount > 0 ? s.inkCount : s.posterizeLevels, 2, 8);
	if (s.hueDetect) {
		detail::floodSelectInks(img, want, s.satFloor, s.despeckleArea, labels, colors);
	} else {
		detail::kmeansRgb(img, want, labels, colors);
	}
	detail::speckleClean(labels, img.w, img.h);
	detail::maskTransparentLabels(img, labels);
	detail::mergeLockOffInks(labels, colors, lockOff, s.satFloor);
	const std::vector<uint8_t> raw = labels;
	tickProgress(progress, "Field", 0.45f);
	if (cancelled(progress)) {
		return splice();
	}

	const int nLab = static_cast<int>(colors.size());
	if (nLab <= 0) {
		return splice();
	}
	const int field = detail::findField(labels, img.w, img.h, nLab);
	const bool skipField = !s.keepBackground || s.dropBackground || haveLockedField;
	int z = 0;
	if (!skipField) {
		TracePlate plate;
		plate.color = colors[static_cast<size_t>(field)];
		plate.z = z++;
		plate.isField = true;
		TraceShape fieldShape;
		fieldShape.kind = ShapeKind::Rect;
		fieldShape.rectMin = {img.drawX, img.drawY};
		fieldShape.rectMax = {img.drawX + img.drawW, img.drawY + img.drawH};
		fieldShape.path = detail::polyPath({fieldShape.rectMin,
											{fieldShape.rectMax.x, fieldShape.rectMin.y},
											fieldShape.rectMax,
											{fieldShape.rectMin.x, fieldShape.rectMax.y}});
		plate.shapes.push_back(std::move(fieldShape));
		stack.plates.push_back(std::move(plate));
	}

	std::vector<int> area(static_cast<size_t>(nLab), 0);
	for (uint8_t v : labels) {
		if (v < nLab) {
			++area[v];
		}
	}

	std::vector<uint8_t> under(static_cast<size_t>(nLab) * static_cast<size_t>(nLab), 0);
	if (s.completeUnder) {
		for (int inner = 0; inner < nLab; ++inner) {
			if (inner == field) {
				continue;
			}
			for (int outer = 0; outer < nLab; ++outer) {
				if (outer == inner || outer == field) {
					continue;
				}
				if (detail::labelEnclosed(labels, img.w, img.h, inner, outer)) {
					under[static_cast<size_t>(outer * nLab + inner)] = 1;
				}
			}
		}
	}
	std::vector<std::vector<uint8_t>> lockedUnder;
	collectLockedUnder(kept, img, labels, nLab, field, lockedUnder);

	std::vector<int> live;
	for (int i = 0; i < nLab; ++i) {
		if (i == field && (s.keepBackground || s.dropBackground)) {
			continue;
		}
		if (area[static_cast<size_t>(i)] < 8) {
			continue;
		}
		if (detail::inkParked(s, colors[static_cast<size_t>(i)])) {
			continue;
		}
		bool keptLocked = false;
		const float lockTol2 = detail::floodLabTol(s.satFloor) * detail::floodLabTol(s.satFloor);
		for (const auto& plate : kept.plates) {
			if (plate.locked && plate.included && !plate.isField &&
				detail::labCloseCol(plate.color, colors[static_cast<size_t>(i)], lockTol2)) {
				keptLocked = true;
				break;
			}
		}
		if (keptLocked) {
			continue;
		}
		live.push_back(i);
	}
	std::sort(live.begin(), live.end(), [&](int a, int b) {
		return area[static_cast<size_t>(a)] > area[static_cast<size_t>(b)];
	});
	tickProgress(progress, "Plates", 0.55f);
	if (cancelled(progress)) {
		return splice();
	}

	int plateDone = 0;
	const int plateWant = static_cast<int>(live.size());

	for (int lab : live) {
		std::vector<uint8_t> fg(static_cast<size_t>(img.w * img.h), 0);
		const std::vector<uint8_t>* tagged = nullptr;
		if (lab < static_cast<int>(lockedUnder.size()) &&
			!lockedUnder[static_cast<size_t>(lab)].empty()) {
			tagged = &lockedUnder[static_cast<size_t>(lab)];
		}
		for (size_t p = 0; p < fg.size(); ++p) {
			const int v = labels[p];
			if (v == lab ||
				(s.completeUnder && v < nLab && under[static_cast<size_t>(lab * nLab + v)] != 0) ||
				(tagged && (*tagged)[p] != 0)) {
				fg[p] = 1;
			}
		}
		TracePlate plate;
		plate.color = colors[static_cast<size_t>(lab)];
		plate.z = z++;
		if (s.hatchAsFill && detail::hatchy(raw, img.w, img.h, lab)) {
			plate.fillStyle = 1;
			detail::dilate(fg, img.w, img.h, 2);
		}
		if (s.selectFitPx != 0) {
			detail::fitMask(fg, img.w, img.h, s.selectFitPx);
		}
		if (s.classifyShapes) {
			auto loops = detail::marchingLoops(fg, img.w, img.h);
			detail::finishPlate(fg, std::move(loops), s, img, plate);
		} else {
			detail::outlinePlatePotrace(fg, s, img, plate);
		}
		if (!plate.empty()) {
			stack.plates.push_back(std::move(plate));
		}
		++plateDone;
		tickProgress(progress, "Plates",
					 0.55f + 0.4f * static_cast<float>(plateDone) /
								 static_cast<float>(std::max(1, plateWant)));
		if (cancelled(progress)) {
			return splice();
		}
	}
	const int n = splice();
	completeOccupiedHoles(stack, s.classifyShapes);
	if (s.classifyShapes) {
		detail::completeSharedBoundaries(stack, s.contactTolMm);
		completeOccupiedHoles(stack, true);
	}
	detail::reassignZ(stack);
	return n;
}

ecs::CPath translatePath(const ecs::CPath& src, const glm::vec2& delta) {
	if (delta.x == 0.f && delta.y == 0.f) {
		return src;
	}
	ecs::CPath out = src;
	for (auto& cmd : out.commands) {
		switch (cmd.type) {
		case ecs::CPath::Cmd::MoveTo:
		case ecs::CPath::Cmd::LineTo:
		case ecs::CPath::Cmd::ArcTo:
			cmd.p += delta;
			break;
		case ecs::CPath::Cmd::QuadTo:
			cmd.p += delta;
			cmd.c1 += delta;
			break;
		case ecs::CPath::Cmd::CubicTo:
			cmd.p += delta;
			cmd.c1 += delta;
			cmd.c2 += delta;
			break;
		case ecs::CPath::Cmd::Close:
			break;
		}
	}
	return out;
}

} // namespace

namespace detail {

void reassignZ(TraceStack& st) {
	for (int z = 0; z < static_cast<int>(st.plates.size()); ++z) {
		st.plates[static_cast<size_t>(z)].z = z;
	}
}

} // namespace detail

int flattenStack(const TraceStack& stack, ecs::CPaths& out) {
	out.clear();
	for (const auto& plate : stack.plates) {
		if (!plate.included) {
			continue;
		}
		for (const auto& shape : plate.shapes) {
			if (shape.path.empty()) {
				continue;
			}
			const int idx = static_cast<int>(out.paths.size());
			out.paths.push_back(shape.path);
			out.pathFilled.resize(static_cast<size_t>(idx) + 1, shape.stroked ? 0 : 1);
			out.pathStroked.resize(static_cast<size_t>(idx) + 1, shape.stroked ? 1 : 0);
			out.pathColors.resize(static_cast<size_t>(idx) + 1, ecs::CColor::fromRgba(plate.color));
			out.pathStrokeColors.resize(static_cast<size_t>(idx) + 1,
										ecs::CColor::fromRgba(plate.color));
			out.pathStrokeWidths.resize(static_cast<size_t>(idx) + 1,
										shape.stroked ? std::max(0.5f, shape.strokeWidth) : 0.f);
			out.pathFillRule.resize(static_cast<size_t>(idx) + 1, shape.evenOdd);
		}
	}
	return static_cast<int>(out.paths.size());
}

int buildPreviewScene(MEcs& ecs, std::vector<entt::entity>& outLayers, const TraceStack& stack,
					  const glm::vec2& originShift, bool skipField) {
	for (entt::entity e : outLayers) {
		ecs.destroyEntity(e);
	}
	outLayers.clear();
	outLayers.reserve(stack.plates.size());
	for (const auto& plate : stack.plates) {
		if (!plate.included || (skipField && plate.isField)) {
			continue;
		}
		ecs::CPaths bag;
		bag.paths.reserve(plate.shapes.size());
		bag.pathColors.reserve(plate.shapes.size());
		bag.pathFilled.reserve(plate.shapes.size());
		bag.pathStroked.reserve(plate.shapes.size());
		bag.pathStrokeColors.reserve(plate.shapes.size());
		bag.pathStrokeWidths.reserve(plate.shapes.size());
		bag.pathFillRule.reserve(plate.shapes.size());
		for (const auto& shape : plate.shapes) {
			if (shape.path.empty()) {
				continue;
			}
			bag.paths.push_back(translatePath(shape.path, originShift));
			bag.pathColors.push_back(ecs::CColor::fromRgba(plate.color));
			bag.pathFilled.push_back(shape.stroked ? 0u : 1u);
			bag.pathStroked.push_back(shape.stroked ? 1u : 0u);
			bag.pathStrokeColors.push_back(ecs::CColor::fromRgba(plate.color));
			bag.pathStrokeWidths.push_back(shape.stroked ? std::max(0.35f, shape.strokeWidth)
														 : 0.f);
			bag.pathFillRule.push_back(shape.evenOdd ? 1u : 0u);
		}
		if (bag.paths.empty()) {
			continue;
		}
		const entt::entity e = ecs.createEntity("trace-plate");
		ecs::CPlotLayer layer;
		layer.visible = true;
		layer.color = plate.color;
		ecs.addComponent<ecs::CPlotLayer>(e, layer);
		ecs.addComponent<ecs::CPaths>(e, std::move(bag));
		outLayers.push_back(e);
	}
	return static_cast<int>(outLayers.size());
}

int runStack(const rigkit::pixel::Raster& src, const TraceSettings& settings, TraceStack& out,
			 float drawX, float drawY, float drawW, float drawH, Progress* progress,
			 const TraceStack* reserved) {
	if (progress) {
		progress->setCancelable(true);
		progress->begin("Trace");
		progress->tick("Prepare", 0.01f);
	}
	detail::Work img =
		detail::makeWork(src, drawX, drawY, drawW, drawH, settings.workDim, progress);
	const int n = runStackWork(std::move(img), settings, out, progress, reserved);
	if (progress) {
		progress->finish(cancelled(progress) ? "Cancelled" : (n > 0 ? "Done" : "No plates"));
	}
	return n;
}

int run(const rigkit::pixel::Raster& src, const TraceSettings& settings, ecs::CPaths& out,
		float drawX, float drawY, float drawW, float drawH, Progress* progress) {
	TraceStack stack;
	runStack(src, settings, stack, drawX, drawY, drawW, drawH, progress);
	return flattenStack(stack, out);
}

int runGrey(const ecs::CWorkingRaster& src, const TraceSettings& settings, ecs::CPaths& out,
			Progress* progress) {
	rigkit::pixel::Raster rgba;
	rgba.width = src.w;
	rgba.height = src.h;
	rgba.rgba.assign(static_cast<size_t>(std::max(0, src.w * src.h) * 4), 255);
	if (!src.empty()) {
		for (int i = 0; i < src.w * src.h; ++i) {
			const uint8_t y = src.grey[static_cast<size_t>(i)];
			uint8_t* p = rgba.rgba.data() + static_cast<size_t>(i * 4);
			p[0] = y;
			p[1] = y;
			p[2] = y;
			p[3] = 255;
		}
	}
	TraceSettings s = settings;
	s.hueDetect = false;
	return run(rgba, s, out, src.drawX, src.drawY, src.drawW, src.drawH, progress);
}

const char* shapeKindName(ShapeKind kind) {
	switch (kind) {
	case ShapeKind::Line:
		return "Line";
	case ShapeKind::Rect:
		return "Rect";
	case ShapeKind::Ellipse:
		return "Ellipse";
	case ShapeKind::Polygon:
		return "Polygon";
	case ShapeKind::Star:
		return "Star";
	case ShapeKind::Arc:
		return "Arc";
	case ShapeKind::Ring:
		return "Ring";
	case ShapeKind::Capsule:
		return "Capsule";
	case ShapeKind::Stroke:
		return "Stroke";
	case ShapeKind::Path:
		return "Path";
	}
	return "Path";
}

const char* polyFamilyName(PolyFamily family) {
	switch (family) {
	case PolyFamily::Regular:
		return "Regular";
	case PolyFamily::Triangle:
		return "Triangle";
	case PolyFamily::RightTriangle:
		return "Right triangle";
	case PolyFamily::Rhombus:
		return "Rhombus";
	case PolyFamily::Parallelogram:
		return "Parallelogram";
	case PolyFamily::Trapezium:
		return "Trapezium";
	case PolyFamily::Kite:
		return "Kite";
	}
	return "Regular";
}

std::string plateInkName(const TracePlate& plate) {
	if (plate.isField) {
		return "Field";
	}
	const float r = plate.color.r;
	const float g = plate.color.g;
	const float b = plate.color.b;
	const float mx = std::max(r, std::max(g, b));
	const float mn = std::min(r, std::min(g, b));
	const float sat = (mx <= 1e-6f) ? 0.f : (mx - mn) / mx;
	if (mx < 0.14f) {
		return "Black";
	}
	if (sat < 0.12f && mx > 0.88f) {
		return "White";
	}
	if (sat < 0.12f) {
		return "Grey";
	}
	const float d = mx - mn;
	float h = 0.f;
	if (mx == r) {
		h = std::fmod((g - b) / d, 6.f);
	} else if (mx == g) {
		h = (b - r) / d + 2.f;
	} else {
		h = (r - g) / d + 4.f;
	}
	h *= 60.f;
	if (h < 0.f) {
		h += 360.f;
	}
	if (h < 30.f || h >= 330.f) {
		return "Red";
	}
	if (h < 75.f) {
		return "Yellow";
	}
	if (h < 160.f) {
		return "Green";
	}
	if (h < 200.f) {
		return "Cyan";
	}
	if (h < 270.f) {
		return "Blue";
	}
	return "Magenta";
}

} // namespace trace
} // namespace rigkit

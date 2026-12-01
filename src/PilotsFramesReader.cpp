#include "pilots/io/PilotsFramesReader.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <string_view>
#include <unordered_set>

#include "pilots/core/Timestep.hpp"
#include "pilots/util/Parse.hpp"

namespace pilots {
namespace {

bool is_token(std::string_view value) {
  return !value.empty() && std::all_of(value.begin(), value.end(), [](unsigned char c) {
    return c >= '!' && c <= '~';
  });
}

// from_chars does not accept a leading plus. Never turn "+-1" into "-1".
std::string_view numeric_token(std::string_view value) {
  if (value.starts_with('+')) {
    value.remove_prefix(1);
    if (value.starts_with('-')) return {};
  }
  return value;
}

} // namespace

PilotsFramesReader::PilotsFramesReader(const std::string& path)
    : input_(path, std::ios::binary) {
  if (!input_) throw error("cannot open input '" + path + "'");
  read_header();
}

std::runtime_error PilotsFramesReader::error(const std::string& detail) const {
  return std::runtime_error("pilots_frames_v1 line " + std::to_string(line_number_) + ": " + detail);
}

bool PilotsFramesReader::read_line() {
  if (!std::getline(input_, line_)) {
    if (input_.bad() || !input_.eof()) throw error("error reading input");
    return false;
  }
  ++line_number_;
  // Binary mode counts an optional CR in line_ and an extracted LF separately.
  bytes_read_ += line_.size() + (input_.eof() ? 0 : 1);
  split_ws(line_, fields_);
  return true;
}

void PilotsFramesReader::require_line(const char* kind) {
  if (!read_line()) throw error(std::string("truncated input, expected ") + kind);
}

std::string PilotsFramesReader::header_value(std::string_view name) {
  if (!read_line() || fields_.size() != 2 || fields_[0] != name || !is_token(fields_[1])) {
    throw error("expected '" + std::string(name) + "' followed by one printable ASCII token");
  }
  return std::string(fields_[1]);
}

template <typename Integer>
Integer PilotsFramesReader::integer(std::string_view value, const char* name) const {
  value = numeric_token(value);
  Integer result{};
  if (value.empty() || !parse_int(value, result)) throw error(std::string("invalid integer ") + name);
  return result;
}

double PilotsFramesReader::number(std::string_view value, const char* name) const {
  value = numeric_token(value);
  if (value.empty()) throw error(std::string("invalid ") + name);
  double result = 0;
  const char* end = value.data() + value.size();
  const auto parsed = std::from_chars(value.data(), end, result);
  if (parsed.ec != std::errc{} || parsed.ptr != end || !std::isfinite(result)) {
    throw error(std::string("expected a finite number for ") + name);
  }
  return result;
}

double PilotsFramesReader::length(std::string_view value, const char* name) const {
  const double converted = number(value, name) * scale_;
  if (!std::isfinite(converted)) throw error(std::string("angstrom conversion overflow for ") + name);
  return converted;
}

void PilotsFramesReader::read_header() {
  if (header_value("PILOTS_FRAMESET") != "1") throw error("unsupported PILOTS_FRAMESET version");
  metadata_.source_length_unit = header_value("length_unit");
  if (metadata_.source_length_unit == "nm") scale_ = 10.0;
  else if (metadata_.source_length_unit != "angstrom") throw error("unsupported length_unit");
  metadata_.analysis_length_unit = "angstrom";
  metadata_.step_seconds = number(header_value("step_seconds"), "step_seconds");
  if (*metadata_.step_seconds <= 0) throw error("step_seconds must be positive");
  metadata_.model_id = header_value("model_id");
  metadata_.parent_id = header_value("parent_id");
  metadata_.protocol_id = header_value("protocol_id");
  metadata_.coordinates = header_value("coordinates");
  if (metadata_.coordinates != "unwrapped_cartesian") throw error("expected unwrapped_cartesian coordinates");
  if (header_value("pbc") != "xyz") throw error("only fully periodic 'pbc xyz' cells are supported");

  const int count = integer<int>(header_value("species"), "species count");
  if (count <= 0) throw error("species count must be positive");
  std::unordered_set<std::string> labels;
  for (int i = 0; i < count; ++i) {
    require_line("TYPE record");
    if (fields_.size() != 3 || fields_[0] != "TYPE" || !is_token(fields_[2])) {
      throw error("expected TYPE, a positive type ID and a printable ASCII species label");
    }
    const int type = integer<int>(fields_[1], "species type");
    if (type <= 0) throw error("species type must be positive");
    const std::string label(fields_[2]);
    if (!metadata_.species.emplace(type, label).second) throw error("duplicate species type");
    if (!labels.insert(label).second) throw error("duplicate species label");
  }

  require_line("columns");
  const std::vector<std::string_view> atoms{"columns", "id", "type", "xu", "yu", "zu"};
  const std::vector<std::string_view> molecules{"columns", "id", "type", "mol", "xu", "yu", "zu"};
  has_mol_ = fields_ == molecules;
  if (!has_mol_ && fields_ != atoms) throw error("expected columns id type [mol] xu yu zu");
}

void PilotsFramesReader::set_expected_timestep_stride(std::int64_t stride) {
  if (stride <= 0) throw error("expected_timestep_stride must be positive");
  if (first_step_) throw error("set expected_timestep_stride before reading frames");
  expected_stride_ = stride;
}

bool PilotsFramesReader::next(Frame& frame) {
  if (failed_) throw error("cannot continue after a malformed input frame");
  try {
    return read_frame(frame);
  } catch (...) {
    failed_ = true;
    throw;
  }
}

bool PilotsFramesReader::read_frame(Frame& frame) {
  if (!read_line()) {
    if (!previous_step_) throw error("missing first FRAME");
    return false;
  }
  if (fields_.size() != 3 || fields_[0] != "FRAME") throw error("expected FRAME, step and atom count");
  const auto step = integer<std::int64_t>(fields_[1], "timestep");
  const auto count = integer<std::size_t>(fields_[2], "atom count");
  if (count == 0) throw error("atom count must be positive");
  if (previous_step_) {
    const auto delta = checked_timestep_delta(step, *previous_step_);
    checked_timestep_delta(step, *first_step_);
    if (expected_stride_ && delta != *expected_stride_) {
      throw error("expected_timestep_stride " + std::to_string(*expected_stride_) +
                  ", observed " + std::to_string(delta) + " at step " + std::to_string(step));
    }
    if (count != ids_.size()) throw error("atom count changed");
  }

  require_line("BOX");
  if (fields_.size() != 10 || fields_[0] != "BOX") throw error("expected BOX with nine cell parameters");
  Box box;
  box.xlo = length(fields_[1], "xlo"); box.xhi = length(fields_[2], "xhi");
  box.ylo = length(fields_[3], "ylo"); box.yhi = length(fields_[4], "yhi");
  box.zlo = length(fields_[5], "zlo"); box.zhi = length(fields_[6], "zhi");
  box.xy = length(fields_[7], "xy"); box.xz = length(fields_[8], "xz"); box.yz = length(fields_[9], "yz");
  box.triclinic = box.xy != 0 || box.xz != 0 || box.yz != 0;
  box.validate();

  frame.has_type = true;
  frame.has_mol = has_mol_;
  frame.bind_extra_schema(&schema_);
  frame.extra_present.clear();
  frame.extra_values.clear();
  if (previous_step_) {
    frame.resize(count);
    seen_.assign(count, 0);
  } else {
    // Do not allocate until atom records actually arrive. A damaged first
    // frame can declare an arbitrarily large count and then end immediately.
    frame.resize(0);
  }
  const std::size_t coord = has_mol_ ? 3 : 2;
  for (std::size_t row = 0; row < count; ++row) {
    require_line("atom row");
    if (fields_.size() != coord + 3) throw error("atom row does not match declared columns");
    const auto id = integer<std::int64_t>(fields_[0], "atom ID");
    const auto type = integer<int>(fields_[1], "atom type");
    if (id <= 0) throw error("atom ID must be positive");
    if (!metadata_.species.contains(type)) throw error("undeclared species type " + std::to_string(type));
    const auto mol = has_mol_ ? integer<std::int64_t>(fields_[2], "molecule ID") : 0;
    if (mol < 0) throw error("molecule ID must be nonnegative");
    const double x = length(fields_[coord], "xu");
    const double y = length(fields_[coord+1], "yu");
    const double z = length(fields_[coord+2], "zu");
    if (!previous_step_) {
      if (!index_.emplace(id, row).second) throw error("duplicate atom ID " + std::to_string(id));
      ids_.push_back(id);
      types_.push_back(type);
      if (has_mol_) molecules_.push_back(mol);
      frame.xu.push_back(x); frame.yu.push_back(y); frame.zu.push_back(z);
    } else {
      const auto it = index_.find(id);
      if (it == index_.end()) throw error("unknown atom ID " + std::to_string(id));
      const auto slot = it->second;
      if (seen_[slot]) throw error("duplicate atom ID " + std::to_string(id));
      if (type != types_[slot]) throw error("species type changed for atom ID " + std::to_string(id));
      if (has_mol_ && mol != molecules_[slot]) throw error("molecule ID changed for atom ID " + std::to_string(id));
      seen_[slot] = 1;
      frame.xu[slot] = x; frame.yu[slot] = y; frame.zu[slot] = z;
    }
  }

  frame.natoms = count;
  frame.timestep = step;
  frame.box = box;
  frame.species_labels = &metadata_.species;
  frame.id = ids_;
  frame.type = types_;
  frame.mol = molecules_;
  if (!previous_step_) first_step_ = step;
  previous_step_ = step;
  last_frame_end_ = bytes_read_;
  return true;
}

} // namespace pilots

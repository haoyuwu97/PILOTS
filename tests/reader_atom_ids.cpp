#include "pilots/io/LammpsDumpReader.hpp"

#include <csignal>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;

namespace {

void require(bool condition, const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}

// The two rows have distinct coordinates and charges, even after reordering.
std::string frame(int step, const std::string& first, const std::string& second) {
  return "ITEM: TIMESTEP\n" + std::to_string(step) +
         "\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
         "ITEM: ATOMS id xu yu zu q\n" + first + " 1 2 3 -0.5\n" + second + " 4 5 6 0.5\n";
}

void write_dump(const fs::path& path, const std::string& content,
                std::ios::openmode mode = std::ios::trunc) {
  std::ofstream out(path, std::ios::binary | mode);
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out << content;
  out.close();
}

void check_permutation(const fs::path& path, std::int64_t id) {
  const auto token = std::to_string(id);
  const auto first = frame(0, token, "1");
  const auto second = frame(1, "1", token);
  write_dump(path, first + second);
  pilots::LammpsDumpReader reader(path.string());
  pilots::Frame data;
  require(reader.next(data) && reader.tell_offset() == first.size(), "first frame or offset");
  data = pilots::Frame{};  // A reader consumer may retain each completed Frame separately.
  require(reader.next(data) && data.timestep == 1, "permuted frame missing");
  require(data.id.at(0) == id && data.id.at(1) == 1, "canonical ID order changed");
  require(data.xu.at(0) == 4 && data.yu.at(0) == 5 && data.zu.at(0) == 6 &&
          data.xu.at(1) == 1 && data.yu.at(1) == 2 && data.zu.at(1) == 3,
          "coordinates assigned to wrong ID");
  const auto q = data.require_dfield("q");
  require(q[0] == 0.5 && q[1] == -0.5, "charge assigned to wrong ID");
  require(reader.tell_offset() == first.size() + second.size() && !reader.next(data),
          "complete trajectory boundary");
}

void check_rejection(const fs::path& path, const std::string& canonical,
                     const std::string& next_first, const std::string& next_second) {
  const auto good = frame(0, canonical, "1");
  write_dump(path, good + frame(1, next_first, next_second));
  pilots::LammpsDumpReader reader(path.string());
  pilots::Frame data;
  require(reader.next(data), "first frame missing");
  try {
    reader.next(data);
  } catch (const std::runtime_error&) {
    require(reader.tell_offset() == good.size(), "invalid frame advanced checkpoint offset");
    return;
  }
  throw std::runtime_error("reader accepted invalid IDs " + next_first + ", " + next_second);
}

void check_identity_change_offset(const fs::path& path) {
  const std::string header = "\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n"
                             "0 10\n0 10\n0 10\nITEM: ATOMS id type mol xu yu zu\n";
  const auto good = "ITEM: TIMESTEP\n10" + header + "31 1 8 0 0 0\n7 2 9 1 0 0\n";
  const auto next = "ITEM: TIMESTEP\n20" + header + "7 2 9 1 0 0\n31 1 9 0 0 0\n";
  write_dump(path, good + next);
  pilots::LammpsDumpReader reader(path.string());
  pilots::Frame data;
  require(reader.next(data), "first frame missing before molecule reassignment");
  try {
    reader.next(data);
  } catch (const std::runtime_error& error) {
    require(std::string(error.what()).find("molecule") != std::string::npos, error.what());
    require(reader.tell_offset() == good.size(), "mixed-topology frame advanced checkpoint offset");
    return;
  }
  throw std::runtime_error("accepted molecule reassignment on the final row of a frame");
}

void check_partial_retry(const fs::path& path) {
  const auto first = frame(0, "2", "1");
  const auto second = frame(1, "1", "2");
  const auto last_row = second.rfind('\n', second.size() - 2) + 1;
  write_dump(path, first + second.substr(0, last_row));
  pilots::LammpsDumpReader reader(path.string());
  pilots::Frame data;
  require(reader.next(data), "initial frame missing before follow");
  volatile std::sig_atomic_t stop = 1;
  reader.set_stop_flag(&stop);
  reader.set_follow(true);
  require(!reader.next(data) && reader.tell_offset() == first.size(),
          "partial follow frame advanced offset");
  write_dump(path, second.substr(last_row), std::ios::app);
  reader.seek_offset(reader.tell_offset());
  reader.set_follow(false);
  require(reader.next(data) && data.xu.at(0) == 4 && data.xu.at(1) == 1,
          "partial-frame retry did not restore ID mapping");
}

void check_unterminated_id(const fs::path& path) {
  const std::string header =
      "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
      "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\nITEM: ATOMS xu yu zu id\n";
  const auto first = header + "0 0 0 1\n1 1 1 12\n";
  auto second = header;
  second.replace(second.find("\n0\n"), 3, "\n1\n");
  second += "2 2 2 1\n3 3 3 1";
  write_dump(path, first + second);
  pilots::LammpsDumpReader reader(path.string());
  pilots::Frame data;
  require(reader.next(data), "first frame missing before unterminated ID");
  volatile std::sig_atomic_t stop = 1;
  reader.set_stop_flag(&stop);
  reader.set_follow(true);
  require(!reader.next(data) && reader.tell_offset() == first.size(),
          "follow accepted a partial ID token");
  write_dump(path, "2\n", std::ios::app);
  reader.seek_offset(reader.tell_offset());
  require(reader.next(data) && data.xu.at(0) == 2 && data.xu.at(1) == 3,
          "follow did not recover the completed ID");
}

void check_partial_scaled_header(const fs::path& path) {
  // The ending "zs" is the beginning of "zsu" in the writer's next batch.
  write_dump(path, "ITEM: TIMESTEP\n42\nITEM: NUMBER OF ATOMS\n1\n"
                   "ITEM: BOX BOUNDS pp pp pp\n-2 6\n3 7\n-8 8\n"
                   "ITEM: ATOMS id xsu ysu zs");
  pilots::LammpsDumpReader reader(path.string());
  pilots::Frame data;
  volatile std::sig_atomic_t stop = 1;
  reader.set_stop_flag(&stop);
  reader.set_follow(true);
  require(!reader.next(data) && reader.tell_offset() == 0,
          "partial scaled header published the first frame");
  write_dump(path, "u\n31 1.25 -0.5 0.75\n", std::ios::app);
  reader.seek_offset(0);
  require(reader.next(data) && data.timestep == 42 && data.id.at(0) == 31 &&
          data.xu.at(0) == 8 && data.yu.at(0) == 1 && data.zu.at(0) == 4,
          "follow did not recover the completed scaled header and coordinates");
  require(data.require_dfield("xsu")[0] == 1.25 && data.require_dfield("zsu")[0] == 0.75,
          "scaled input fields lost their original fractional values");
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "usage: reader_atom_ids <temporary-directory-parent>\n";
    return 2;
  }
  try {
    const fs::path parent(argv[1]);
    fs::create_directories(parent);
    fs::path dir;
    for (unsigned int n = 0; ; ++n) {
      dir = parent / ("pilots-reader-atom-ids-" + std::to_string(n));
      if (fs::create_directory(dir)) break;
    }
    const auto path = dir / "input.dump";
    check_permutation(path, 2);
    check_permutation(path, std::numeric_limits<std::int64_t>::max());
    check_rejection(path, "2", "1", "1");             // dense ID map
    check_rejection(path, "10000000", "1", "1");      // sparse ID map
    check_rejection(path, "2", "1", "3");             // unknown ID
    check_rejection(path, "2", "1", "2.5");
    check_rejection(path, "2", "1", "2junk");
    check_identity_change_offset(path);
    check_partial_retry(path);
    check_unterminated_id(path);
    check_partial_scaled_header(path);
    fs::remove(path);
    fs::remove(dir);
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}

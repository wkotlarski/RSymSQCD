#include "XSections/XSection_HnonC.hpp"
#include "XSections/XSection_SC.hpp"
#include "XSections/XSection_Tree.hpp"
#include "XSections/XSection_Virt.hpp"
#include "card.hpp"
#include "git_revision.hpp"
#include "pdf_table.hpp"
#include "quadrature.hpp"
#include "splitting_kernels.hpp"
#include "utils.hpp"
#include "version.hpp"

// models
#include "channel_lists.hpp"
#include "loop_functions.hpp"
#include "models/MRSSM.hpp"
#include "models/MRSSM_channels.hpp"
#include "models/MSSM.hpp"
#include "models/MSSM_channels.hpp"
#include "models/Sgluons.hpp"
#include "nlo_channel.hpp"
#include "uncertainties.hpp"

#include "LHAPDF/LHAPDF.h"
#include "spdlog/fmt/fmt.h"
#include "spdlog/sinks/stdout_color_sinks.h"
#include "spdlog/spdlog.h"
#include <boost/program_options.hpp>
#include <boost/property_tree/ini_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

using namespace std;
using namespace std::chrono_literals;
namespace po = boost::program_options;

namespace {

/// Tests by opening the file; an existing file keeps its content, a new one is
/// removed again.
bool is_writable(std::string const &file) {
   std::error_code ec;
   const bool existed = std::filesystem::exists(file, ec);
   const bool writable = std::ofstream(file, std::ios::app).is_open();
   if (writable && !existed) {
      std::filesystem::remove(file, ec);
   }
   return writable;
}

int run(int argc, char *argv[]) {

   boost::program_options::positional_options_description p;
   p.add("card", -1);

   // program options
   boost::program_options::options_description desc("Options");
   desc.add_options()("help,h", "produce help message")(
      "version,v",
      "display the version number")("output,o", po::value<string>(),
                                    "write the results to this JSON file, "
                                    "with or without .json (default: no "
                                    "file)")(
      "precision", po::value<std::vector<string>>()->composing(),
      "relative accuracy 10^-n of the parts of the cross section, "
      "\"part=n,...\" (default: born=6,virt=4,sc=6,hard=4; sc: soft + "
      "collinear; hard: hard real emission, with scheme = DS relative to "
      "sc)")("set", po::value<std::vector<string>>()->composing(),
             "override a run-card entry, \"section.key=value\" (e.g. --set "
             "masses.gluino=2500 or "
             "--set collider.sqrt_s=13.6e3); can be repeated, a later "
             "one wins")(
      "subprocess", po::value<string>()->default_value(""),
      "compute only this partonic channel (names: --list-subprocesses)")(
      "list-subprocesses", po::bool_switch(),
      "list the partonic channels of the card's process and order, and "
      "exit")("log-level", po::value<string>()->default_value("info"),
              "trace, info, warn, error, critical or off")(
      "verbosity", po::value<std::vector<string>>()->composing(),
      "messages of the integration of the parts, \"part=n,...\" (default 0; "
      "hard, from Vegas: up to 3)");

   // not in --help: the positional argument, and options for development only
   // (without one of the parts the sum isn't a physical cross section)
   boost::program_options::options_description all_options;
   all_options.add(desc).add_options()("card",
                                       po::value<std::vector<string>>())(
      "enable-born", po::value<bool>()->default_value(true))(
      "enable-virt", po::value<bool>()->default_value(true))(
      "enable-sc", po::value<bool>()->default_value(true))(
      "enable-hard", po::value<bool>()->default_value(true));

   boost::program_options::variables_map vm;
   const auto parsed = boost::program_options::command_line_parser(argc, argv)
                          .options(all_options)
                          .positional(p)
                          .run();
   for (auto const &option : parsed.options) {
      // only as a positional argument
      if (option.string_key == "card" && option.position_key < 0) {
         throw po::unknown_option("--card");
      }
   }
   boost::program_options::store(parsed, vm);

   if (vm.count("help")) {
      cout << "Usage: RSymSQCD <run card> [options]\n"
              "(- reads the run card from the standard input)\n\n"
           << desc << '\n';
      return 0;
   }
   if (vm.count("version")) {
      std::cout << "RSymSQCD" << ' ' << RSymSQCD_VERSION << std::endl;
      return 0;
   }

   boost::program_options::notify(vm);

   if (const auto n =
          vm.count("card") ? vm["card"].as<std::vector<string>>().size() : 0;
       n != 1) {
      throw po::error(n == 0 ? "no run card given"
                             : "more than one run card given");
   }

   auto part_values = [&vm](const char *option, PartValues const &defaults,
                            int minimum) {
      try {
         return vm.count(option) ? parse_part_values(
                                      vm[option].as<std::vector<std::string>>(),
                                      defaults, minimum)
                                 : defaults;
      } catch (std::invalid_argument const &e) {
         throw po::error(std::string("--") + option + ": " + e.what());
      }
   };
   // Cuhre's error estimate for S+HC is too small by up to ~10: with 5,
   // gu_suLsuLdaggeru for BMP2 is off by 4e-6 fb (40 sigma); with 6 by 6e-7
   // fb, below the errors of the virtual and hard parts. 7 takes 10 times
   // longer.
   const PartValues precision = part_values("precision", {6, 4, 6, 4}, 1);
   const PartValues verbosity = part_values("verbosity", {0, 0, 0, 0}, 0);

   spdlog::set_pattern("[%H:%M:%S] [%^%l%$] : %v");
   auto console = spdlog::stdout_color_mt("console");
   if (vm["log-level"].as<std::string>() == "trace") {
      console->set_level(spdlog::level::trace);
   }
   else if (vm["log-level"].as<std::string>() == "info") {
      console->set_level(spdlog::level::info);
   }
   else if (vm["log-level"].as<std::string>() == "warn") {
      console->set_level(spdlog::level::warn);
   }
   else if (vm["log-level"].as<std::string>() == "error") {
      console->set_level(spdlog::level::err);
   }
   else if (vm["log-level"].as<std::string>() == "critical") {
      console->set_level(spdlog::level::critical);
   }
   else if (vm["log-level"].as<std::string>() == "off") {
      console->set_level(spdlog::level::off);
   }
   else {
      spdlog::get("console")->error("Unknown log-level {}", vm["log-level"].as<std::string>());
      return 1;
   }
   spdlog::get("console")->info("Log level set to {}", vm["log-level"].as<std::string>());

   bool enable_born = vm["enable-born"].as<bool>();
   bool enable_virt = vm["enable-virt"].as<bool>();
   bool enable_sc = vm["enable-sc"].as<bool>();
   bool enable_hard = vm["enable-hard"].as<bool>();

   string card = vm["card"].as<std::vector<string>>().front();
   string subprocess = vm["subprocess"].as<string>();
   const bool list_subprocesses = vm["list-subprocesses"].as<bool>();

   // checked before the calculation, whose results would be lost otherwise
   std::string output_file;
   if (vm.count("output") && !list_subprocesses) {
      output_file = vm["output"].as<string>();
      if (!output_file.ends_with(".json")) {
         output_file += ".json";
      }
      if (!is_writable(output_file)) {
         console->error("JSON output can't be written to {}", output_file);
         return 1;
      }
   }

   boost::property_tree::ptree pt;
   try {
      if (card == "-") {
         boost::property_tree::ini_parser::read_ini(std::cin, pt);
      }
      else {
         boost::property_tree::ini_parser::read_ini(card, pt);
      }
   }
   catch (const std::exception& e) {
      std::cerr << "Error while trying to parse " << card << " (" << e.what() << ")\n";
      return 1;
   }

   if (vm.count("set")) {
      try {
         for (auto const& o : apply_card_overrides(pt, vm["set"].as<std::vector<string>>())) {
            console->info("Run card entry {} = {} (set on the command line)", o.key, o.value);
            if (o.added) {
               console->warn("Run card entry {} isn't in the run card: added", o.key);
            }
         }
      }
      catch (const std::invalid_argument& e) {
         console->error("{}", e.what());
         return 1;
      }
   }

   RunCard rc;
   try {
      rc = read_run_card(pt);
   } catch (const std::invalid_argument &e) {
      console->error("{}: {}", card, e.what());
      return 1;
   }
   console->info("Model {}, process {} at {}", rc.model, rc.process, rc.order);

   try {
      const auto library =
         rc.loop_library ? loop_functions::library_from_name(*rc.loop_library)
                         : loop_functions::default_library();
      loop_functions::set_library(library);
      console->info("Loop library: {} ({})",
                    loop_functions::library_name(library),
                    loop_functions::library_credits(library));
   } catch (const std::exception &e) {
      console->error("{}", e.what());
      return 1;
   }

   enum class Order { LO, NLO /*, NLO+NLL*/ };
   const Order order = rc.order == "LO" ? Order::LO : Order::NLO;

   enum class Model {
       MRSSM,
       MSSM,
       Sgluons
   };

   MSSMParameters mssm_params{};
   const int n_squark_flavours =
      rc.squark_flavours; ///< final-state squark flavours (d, u, s, c, b)
   if (n_squark_flavours != RunCard{}.squark_flavours &&
       !rc.process.starts_with("pp_sq")) {
      console->warn("process.squark_flavours has no effect for {} (only for "
                    "processes summed over the squark flavours, pp_sq...)",
                    rc.process);
   }
   MRSSMParameters mrssm_params{};
   SgluonParameters sgluon_params{};
   Model model{};
   if (rc.model == "MRSSM") {
      model = Model::MRSSM;
      mrssm_params.MassTop = *rc.top;
      mrssm_params.MassGlu = *rc.gluino;
      mrssm_params.MasssigmaO = *rc.pseudoscalar_sgluon;
      mrssm_params.MassSq = *rc.squarks;
      mrssm_params.WidthGlu =
         rc.signed_width_over_mass() * mrssm_params.MassGlu;
      mrssm_params.WidthSq = rc.signed_width_over_mass() * mrssm_params.MassSq;
      // measured: LoopTools' integrals are fine at 30 gluino masses, and the
      // integration of g g -> gluino pair doesn't finish from 35 on
      if (order == Order::NLO && rc.process == "pp_glglbar" &&
          loop_functions::get_library() == loop_functions::Library::LoopTools &&
          mrssm_params.MasssigmaO > 30. * mrssm_params.MassGlu) {
         console->warn(
            "LoopTools isn't accurate for sgluons heavier than about 30 "
            "gluino masses: the virtual part may be wrong or not finish. Use "
            "Collier ({})",
            loop_functions::collier_available()
               ? "loop_library = Collier in the run card"
               : "build with ENABLE_COLLIER=On");
      }
   } else if (rc.model == "MSSM") {
      model = Model::MSSM;
      mssm_params.MassTop = *rc.top;
      mssm_params.MassGlu = *rc.gluino;
      mssm_params.MassSq = *rc.squarks;
      mssm_params.WidthGlu = rc.signed_width_over_mass() * mssm_params.MassGlu;
      mssm_params.WidthSq = rc.signed_width_over_mass() * mssm_params.MassSq;
   } else {
      model = Model::Sgluons;
      sgluon_params.mO = *rc.sgluon;
      sgluon_params.mt = *rc.top;
   }

   enum class Process {
       pp_OO,
       pp_suLsuR,
       pp_sqLsqR,
       pp_sqLsqR_w_cc,
       pp_suLsuLdagger,
       pp_sqsqdagger,
       pp_glglbar,
       pp_sqgl_w_cc,
       pp_sqsq_w_cc, ///< MSSM: squark squark + antisquark antisquark
       pp_glgl,      ///< MSSM: (Majorana) gluino pair
       pp_susu       ///< MSSM: suL suL, suR suR and suL suR from u u and g u
   };

   Process channel;
   if (rc.process == "pp_suLsuR") {
      channel = Process::pp_suLsuR;
   } else if (rc.process == "pp_sqLsqR") {
      channel = Process::pp_sqLsqR;
   } else if (rc.process == "pp_sqLsqR+cc") {
      channel = Process::pp_sqLsqR_w_cc;
   } else if (rc.process == "pp_suLsuLdagger") {
      channel = Process::pp_suLsuLdagger;
   } else if (rc.process == "pp_sqsqdagger") {
      channel = Process::pp_sqsqdagger;
   } else if (rc.process == "pp_OO") {
      channel = Process::pp_OO;
   } else if (rc.process == "pp_glglbar") {
      channel = Process::pp_glglbar;
   } else if (rc.process == "pp_sqgl+cc") {
      channel = Process::pp_sqgl_w_cc;
   } else if (rc.process == "pp_sqsq+cc") {
      channel = Process::pp_sqsq_w_cc;
   } else if (rc.process == "pp_glgl") {
      channel = Process::pp_glgl;
   } else if (rc.process == "pp_susu") {
      channel = Process::pp_susu;
   } else {
      console->error("{}: unknown process {}", card, rc.process);
      return 1;
   }

   nlohmann::json j;
   j["process"] = rc.process;
   j["sqrt(S)"] = rc.sqrt_s;
   j["mu_r"] = rc.mu_r;
   j["mu_f"] = rc.mu_f;
   j["pdf"] = rc.pdf;
   switch (model) {
      case Model::MRSSM:
         j["masses"] = {{"gluino", *rc.gluino},
                        {"pseudoscalar sgluon", *rc.pseudoscalar_sgluon},
                        {"top", *rc.top},
                        {"squarks", *rc.squarks}};
         j["squark flavours"] = rc.squark_flavours;
         break;
      case Model::MSSM:
         j["masses"] = {
            {"gluino", *rc.gluino}, {"top", *rc.top}, {"squarks", *rc.squarks}};
         j["squark flavours"] = rc.squark_flavours;
         break;
      case Model::Sgluons:
         j["masses"] = {{"sgluon", *rc.sgluon}, {"top", *rc.top}};
         break;
   }

   // set PDFs
   LHAPDF::setVerbosity(0);
   std::unique_ptr<LHAPDF::PDF> pdf;
   try {
      pdf.reset(LHAPDF::mkPDF(rc.pdf));
   } catch (const std::exception &e) {
      console->error("{}: PDF set {} can't be loaded ({})", card, rc.pdf,
                     e.what());
      return 1;
   }
   stringstream ss;
   ss << "Using " << pdf->set().name() << " PDF set, member #" << pdf->memberID()
      << ", version " << pdf->dataversion() << "; LHAPDF ID = " << pdf->lhapdfID();
   console->info(ss.str());
   // 5 light flavours are built into the flavour sums and the splitting
   // functions
   if (pdf->info().has_key("NumFlavors")) {
      if (const int nf = pdf->info().get_entry_as<int>("NumFlavors"); nf != 5) {
         console->warn(
            "The PDF set {} has {} flavours, but RSymSQCD calculates "
            "with 5: the result isn't consistent",
            rc.pdf, nf);
      }
   }

   // parameters used by both LO and NLO calculations
   const double muR = rc.mu_r;
   const double muF = rc.mu_f;

   XSectionParameters parameters;
   parameters.sqrtS = rc.sqrt_s;
   parameters.muR =  muR;
   parameters.muF =  muF;
   parameters.pdf = pdf.get();
   // scale variation: the PDFs at muF, then at its variations
   const bool vary_scales =
      rc.mu_r_factors.size() > 1 || rc.mu_f_factors.size() > 1;
   if (vary_scales) {
      for (auto const &[name, mu, factors] :
           {std::tuple{"mu_r", muR, &rc.mu_r_factors},
            {"mu_f", muF, &rc.mu_f_factors}}) {
         for (double factor : *factors) {
            if (factor != 1. && !pdf->inRangeQ(factor * mu)) {
               console->error("{}: uncertainties.{}: the scale {} GeV is "
                              "outside of the PDF set's range ({} to {} GeV)",
                              card, name, factor * mu, pdf->qMin(),
                              pdf->qMax());
               return 1;
            }
         }
      }
   }
   // of the cross section at the order of the card (--enable-...)
   const bool all_parts =
      enable_born &&
      (order == Order::LO || (enable_virt && enable_sc && enable_hard));
   if (!all_parts) {
      console->warn("Not all parts of the cross section are calculated "
                    "(--enable-...): the sums aren't physical cross sections, "
                    "{} left out",
                    enable_born ? "NLO and NLO/LO are" : "the totals are");
   }
   if ((vary_scales || rc.pdf_uncertainty) && !all_parts) {
      console->error("The uncertainties ([uncertainties]) need all parts of "
                     "the cross section (--enable-...)");
      return 1;
   }
   // the other members of the PDF set
   std::vector<std::unique_ptr<LHAPDF::PDF>> pdf_members;
   if (rc.pdf_uncertainty) {
      if (pdf->memberID() != 0) {
         console->error("{}: uncertainties.pdf = yes needs the central member "
                        "of the PDF set, collider.pdf = {}",
                        card, pdf->set().name());
         return 1;
      }
      try {
         check_pdf_uncertainty(pdf->set());
         for (std::size_t m = 1; m < pdf->set().size(); ++m) {
            pdf_members.emplace_back(pdf->set().mkPDF(static_cast<int>(m)));
         }
      } catch (std::exception const &e) {
         console->error("{}: uncertainties.pdf: no uncertainty from the PDF "
                        "set {} ({})",
                        card, pdf->set().name(), e.what());
         return 1;
      }
   }
   std::vector<PDFTable> pdf_tables;
   // pointers to the central table are used only while the next one is built
   pdf_tables.reserve(rc.mu_f_factors.size() + pdf_members.size() + 1);
   pdf_tables.emplace_back(*pdf, muF);
   for (double factor : rc.mu_f_factors) {
      if (factor != 1.) {
         pdf_tables.emplace_back(*pdf, factor * muF, pdf_tables.data());
      }
   }
   for (auto const &member : pdf_members) {
      pdf_tables.emplace_back(*member, muF, pdf_tables.data());
   }
   parameters.pdf_tables = pdf_tables;

   auto start = chrono::steady_clock::now();

   std::vector<ChannelResult> allChannels;

   // integrates the channels of a list (those selected by --subprocess) with
   // final-state masses m3, m4 and the choice select of the hard matrix
   // elements
   auto run_channels = [&](auto const &model, double m3, double m4,
                           auto const &select, auto const &channels, bool nlo,
                           double dS, double dC, double dS0) {
      using M = std::decay_t<decltype(model)>;
      const HardSelection<M> select_hard_me = select;
      const ChannelSettings settings{parameters,
                                     dS,
                                     dC,
                                     dS0,
                                     precision.born,
                                     precision.virt,
                                     precision.sc,
                                     precision.hard,
                                     verbosity.born,
                                     verbosity.virt,
                                     verbosity.sc,
                                     verbosity.hard,
                                     enable_born,
                                     enable_virt,
                                     enable_sc,
                                     enable_hard};
      if (!list_subprocesses && m3 + m4 >= rc.sqrt_s) {
         console->warn("The final state ({} GeV) isn't below sqrt_s = {} GeV: "
                       "the cross section is 0",
                       m3 + m4, rc.sqrt_s);
      }
      auto selected = [&](auto const &ch) {
         return (subprocess.empty() || subprocess == ch.subprocess()) &&
                (nlo || ch.born);
      };
      // throws if the scheme (DR, DS) isn't available for a channel: before
      // the first integration, not after minutes
      if (nlo && enable_hard && !list_subprocesses) {
         int n_channels = 0, n_ds = 0, n_dr = 0;
         for (auto const &ch : channels) {
            if (selected(ch)) {
               const auto [me, subtraction] = select_hard_me(ch.hard);
               ++n_channels;
               if (subtraction) {
                  ++n_ds;
               } else if (me != ch.hard.no_dr) {
                  ++n_dr;
               }
            }
         }
         const std::string resonances =
            "On-shell resonances in the real emission: ";
         if (n_ds > 0) {
            console->info("{}diagram subtraction (DS) with Γ/m = {} in {} of "
                          "{} channels",
                          resonances, rc.width_over_mass, n_ds, n_channels);
         } else if (n_dr > 0) {
            console->info("{}diagram removal (DR) in {} of {} channels",
                          resonances, n_dr, n_channels);
         } else {
            console->info("{}none, no diagram subtraction or removal",
                          resonances);
         }
      }
      // At NLO channels without a Born come last: the absolute accuracy of
      // their hard part is the relative one times the NLO total of the others
      // over sqrt(number of channels), see XSection_HnonC::integrate. The JSON
      // output keeps the order of the list.
      std::vector<std::optional<ChannelResult>> results(channels.size());
      int n_selected = 0;
      double total = 0.;
      auto run = [&](std::size_t i, double accuracy_scale) {
         ChannelResult chan =
            integrate_channel(model, m3, m4, select_hard_me, channels[i],
                              settings, nlo, accuracy_scale);
         print_to_terminal(chan);
         total += chan.b[0];
         for (auto const &part : {chan.v, chan.s, chan.h}) {
            total += part ? (*part)[0] : 0.;
         }
         results[i] = std::move(chan);
      };
      std::vector<std::size_t> without_born;
      for (std::size_t i = 0; i < channels.size(); ++i) {
         auto const &ch = channels[i];
         if (!selected(ch)) {
            continue;
         }
         if (list_subprocesses) {
            fmt::print("{:<28} {}\n", ch.subprocess(), ch.name);
            continue;
         }
         ++n_selected;
         if (nlo && !ch.born) {
            without_born.push_back(i);
         } else {
            run(i, 0.);
         }
      }
      if (n_selected == 0 && !list_subprocesses) {
         std::string names;
         for (auto const &ch : channels) {
            if (nlo || ch.born) {
               names += "\n   " + ch.subprocess();
            }
         }
         throw std::invalid_argument("unknown subprocess " + subprocess +
                                     "; those of " + rc.process + " at " +
                                     rc.order + " are:" + names);
      }
      const double accuracy_scale =
         std::abs(total) / std::sqrt(std::max(n_selected, 1));
      for (auto i : without_born) {
         run(i, accuracy_scale);
      }
      for (auto &r : results) {
         if (r) {
            allChannels.push_back(std::move(*r));
         }
      }
   };
   // channels without a possible resonance in the real emission
   auto no_resonance = [](auto const &h) {
      return std::make_pair(h.no_dr, std::optional<DiagramSubtraction>{});
   };
   // sgluon pairs (mass m) at LO or NLO
   auto sgluon_pair = [&](auto const &model, double m, auto const &mes,
                          bool nlo, double dS, double dC, double dS0) {
      run_channels(model, m, m, no_resonance, sgluon_pair_channels(mes, nlo),
                   nlo, dS, dC, dS0);
   };
   // squark + gluino at NLO
   auto squark_gluino = [&](auto const &model, auto const &params,
                            auto const &mes, double dS, double dC, double dS0) {
      auto select = [&](auto const &h) {
         return squark_gluino_hard(model, params, h);
      };
      run_channels(model, params.MassSq, params.MassGlu, select,
                   squark_gluino_channels(mes, n_squark_flavours), true, dS, dC,
                   dS0);
   };

   // MSSM pair production (squark pairs, gluino pair) at LO or NLO, from the
   // channel lists of src/models/MSSM/channels.cpp
   auto mssm_pair = [&](Process process, bool nlo, double dS, double dC,
                        double dS0) {
      const MSSM mssm(mssm_params);
      const double msq = mssm_params.MassSq;
      const double mgl = mssm_params.MassGlu;
      MSSMPairProcess p {};
      switch (process) {
      case Process::pp_suLsuLdagger:
         p = MSSMPairProcess::suLsuLdagger;
         break;
      case Process::pp_sqsqdagger:
         p = MSSMPairProcess::sqsqdagger;
         break;
      case Process::pp_sqsq_w_cc:
         p = MSSMPairProcess::sqsq;
         break;
      case Process::pp_glgl:
         p = MSSMPairProcess::glgl;
         break;
      case Process::pp_suLsuR:
         p = MSSMPairProcess::suLsuR;
         break;
      case Process::pp_susu:
         p = MSSMPairProcess::susu;
         break;
      default:
         throw std::logic_error("not an MSSM pair production process");
      }
      // the particle that can go on shell in the real emission: the gluino in
      // squark pairs, the squarks in gluino pairs
      const bool gluinos = p == MSSMPairProcess::glgl;
      const double m = gluinos ? mgl : msq;
      const Resonance res = gluinos ? Resonance {msq, mssm_params.WidthSq, mgl}
                                    : Resonance {mgl, mssm_params.WidthGlu, msq};
      auto select = [&](auto const &h) { return select_hard(mssm, h, res); };
      run_channels(mssm, m, m, select, mssm_channels(p, n_squark_flavours), nlo,
                   dS, dC, dS0);
   };

   // MRSSM pair production (squark pairs, Dirac gluino pair) at LO or NLO, from
   // the channel lists of src/models/MRSSM/channels.cpp
   auto mrssm_pair = [&](Process process, bool nlo, double dS, double dC,
                         double dS0) {
      const MRSSM mrssm(mrssm_params);
      const double msq = mrssm_params.MassSq;
      const double mgl = mrssm_params.MassGlu;
      MRSSMPairProcess p{};
      switch (process) {
      case Process::pp_suLsuR:
         p = MRSSMPairProcess::suLsuR;
         break;
      case Process::pp_sqLsqR:
         p = MRSSMPairProcess::sqLsqR;
         break;
      case Process::pp_sqLsqR_w_cc:
         p = MRSSMPairProcess::sqLsqR_w_cc;
         break;
      case Process::pp_suLsuLdagger:
         p = MRSSMPairProcess::suLsuLdagger;
         break;
      case Process::pp_sqsqdagger:
         p = MRSSMPairProcess::sqsqdagger;
         break;
      case Process::pp_glglbar:
         p = MRSSMPairProcess::glglbar;
         break;
      default:
         throw std::logic_error("not an MRSSM pair production process");
      }
      // the particle that can go on shell in the real emission: the gluino in
      // squark pairs, the squarks in gluino pairs
      const bool gluinos = p == MRSSMPairProcess::glglbar;
      const double m = gluinos ? mgl : msq;
      const Resonance res = gluinos
                               ? Resonance{msq, mrssm_params.WidthSq, mgl}
                               : Resonance{mgl, mrssm_params.WidthGlu, msq};
      auto select = [&](auto const &h) { return select_hard(mrssm, h, res); };
      run_channels(mrssm, m, m, select,
                   mrssm_channels(p, nlo, n_squark_flavours), nlo, dS, dC, dS0);
   };

   switch (order) {
      case Order::LO:
      {
      switch(model) {
         case Model::MRSSM:
         {
            const MRSSM mrssm(mrssm_params);
            switch(channel) {
               case Process::pp_suLsuR:
               case Process::pp_suLsuLdagger:
               case Process::pp_sqLsqR_w_cc:
               case Process::pp_sqLsqR:
               case Process::pp_sqsqdagger:
               case Process::pp_glglbar:
                  mrssm_pair(channel, false, 0., 0., 0.);
                  break;
               // the pseudoscalar sgluon sigma_O (mass m_O)
               case Process::pp_OO:
                  sgluon_pair(
                     mrssm, mrssm_params.MasssigmaO,
                     SgluonPairMEs<MRSSM>{
                        .born_qqbar = &MRSSM::matrixTree_uubar_sigmaOsigmaO,
                        .born_gg = &MRSSM::matrixTree_gg_sigmaOsigmaO},
                     false, 0., 0., 0.);
                  break;
               case Process::pp_sqgl_w_cc:
                  run_channels(mrssm, mrssm_params.MassSq, mrssm_params.MassGlu,
                               no_resonance,
                               mrssm_squark_gluino_lo(n_squark_flavours), false,
                               0., 0., 0.);
                  break;
               default:
                  console->error(
                     "Process {} isn't implemented in the MRSSM at LO",
                     rc.process);
                  return 1;
            } // end of process block
            break;
         }
         case Model::MSSM:
            switch (channel) {
               case Process::pp_suLsuLdagger:
               case Process::pp_sqsqdagger:
               case Process::pp_sqsq_w_cc:
               case Process::pp_glgl:
               case Process::pp_suLsuR:
               case Process::pp_susu:
                  mssm_pair(channel, false, 0., 0., 0.);
                  break;
               case Process::pp_sqgl_w_cc:
               {
                  const MSSM mssm(mssm_params);
                  run_channels(mssm, mssm_params.MassSq, mssm_params.MassGlu,
                               no_resonance,
                               mssm_squark_gluino_lo(n_squark_flavours), false,
                               0., 0., 0.);
                  break;
               }
               default:
                  console->error(
                     "Process {} isn't implemented in the MSSM at LO",
                     rc.process);
                  return 1;
            }
            break;
         case Model::Sgluons:
         {
            const Sgluons sgluons(sgluon_params);
            if (channel == Process::pp_OO) {
               sgluon_pair(sgluons, sgluon_params.mO,
                           SgluonPairMEs<Sgluons>{
                              .born_qqbar = &Sgluons::matrixTree_uubar_OO,
                              .born_gg = &Sgluons::matrixTree_gg_OO},
                           false, 0., 0., 0.);
            } else {
               console->error("Process {} isn't implemented for Sgluons",
                              rc.process);
               return 1;
            }
            break;
         }
      } // end of model block
      break;
      } // end of LO block
      case Order::NLO: {
         const double dS = rc.delta_s;
         // for the matrix elements that are regular in the limit dS -> 0
         // because the phase space parametrization fails if we are exactly on
         // the threshold
         constexpr double dS0 = 1e-9;
         const double dC = rc.delta_c;
         spdlog::get("console")->info(
            "Using phase space slicing parameters δS={0} and δC={1}", dS, dC);
         if (dC > dS) {
            spdlog::get("console")->warn(
               "Warning: δC should be always << than δS");
         }
      switch(model) {
         case Model::MRSSM:
         {
            const MRSSM mrssm(mrssm_params);
            switch(channel) {
               case Process::pp_suLsuR:
               case Process::pp_suLsuLdagger:
               case Process::pp_sqLsqR_w_cc:
               case Process::pp_sqLsqR:
               case Process::pp_sqsqdagger:
               case Process::pp_glglbar:
                  mrssm_pair(channel, true, dS, dC, dS0);
                  break;
               // the pseudoscalar sgluon sigma_O (mass m_O)
               case Process::pp_OO:
                  sgluon_pair(
                     mrssm, mrssm_params.MasssigmaO,
                     SgluonPairMEs<MRSSM>{
                        .born_qqbar = &MRSSM::matrixTree_uubar_sigmaOsigmaO,
                        .born_gg = &MRSSM::matrixTree_gg_sigmaOsigmaO,
                        .virt_qqbar = &MRSSM::matrixVirt_uubar_sigmaOsigmaO,
                        .virt_gg = &MRSSM::matrixVirt_gg_sigmaOsigmaO,
                        .soft_qqbar =
                           &MRSSM::matrixSoft_uubar_sigmaOsigmaOg_finite,
                        .soft_gg = &MRSSM::matrixSoft_gg_sigmaOsigmaOg_finite,
                        .hard_qqbar = &MRSSM::matrixHard_uubar_sigmaOsigmaOg,
                        .hard_gg = &MRSSM::matrixHard_gg_sigmaOsigmaOg,
                        .hard_gq = &MRSSM::matrixHard_gu_sigmaOsigmaOu,
                        .hard_gqbar =
                           &MRSSM::matrixHard_gubar_sigmaOsigmaOubar},
                     true, dS, dC, dS0);
                  break;
               case Process::pp_sqgl_w_cc:
                  squark_gluino(
                     mrssm, mrssm_params,
                     SquarkGluinoMEs<MRSSM>{
                        .born = &MRSSM::matrixTree_ug_suLglbar,
                        .virt = &MRSSM::matrixVirt_ug_suLglbar,
                        .soft = &MRSSM::matrixSoft_ug_suLglbarg_finite,
                        .hard_qg = &MRSSM::matrixHard_ug_suLglbarg,
                        .gg =
                           {.no_dr = &MRSSM::matrixHard_gg_suLglbarubar,
                            .ds = &MRSSM::matrixHard_gg_suLglbarubar_DS,
                            .ds_res45 =
                               &MRSSM::matrixHard_gg_suLglbarubar_DS_res45,
                            .ds_gl = &MRSSM::matrixHard_gg_suLglbarubar_DSgl,
                            .ds_gl_res35 =
                               &MRSSM::matrixHard_gg_suLglbarubar_DSgl_res35},
                        .qqbar =
                           {.no_dr = &MRSSM::matrixHard_uubar_suLglbarubar,
                            .dr = &MRSSM::matrixHard_uubar_suLglbarubar_DR,
                            .ds = &MRSSM::matrixHard_uubar_suLglbarubar_DS,
                            .ds_res45 =
                               &MRSSM::matrixHard_uubar_suLglbarubar_DS_res45,
                            .dr_gl = &MRSSM::matrixHard_uubar_suLglbarubar_DRgl,
                            .ds_gl = &MRSSM::matrixHard_uubar_suLglbarubar_DSgl,
                            .ds_gl_res35 =
                               &MRSSM::
                                  matrixHard_uubar_suLglbarubar_DSgl_res35},
                        .qpqpbar =
                           {.no_dr = &MRSSM::matrixHard_ddbar_suLglbarubar,
                            .dr = &MRSSM::matrixHard_ddbar_suLglbarubar_DR,
                            .ds = &MRSSM::matrixHard_ddbar_suLglbarubar_DS,
                            .ds_res45 =
                               &MRSSM::matrixHard_ddbar_suLglbarubar_DS_res45,
                            .dr_gl = &MRSSM::matrixHard_ddbar_suLglbarubar_DRgl,
                            .ds_gl = &MRSSM::matrixHard_ddbar_suLglbarubar_DSgl,
                            .ds_gl_res35 =
                               &MRSSM::
                                  matrixHard_ddbar_suLglbarubar_DSgl_res35},
                        .qq = {.no_dr = &MRSSM::matrixHard_uu_suLglbaru,
                               .dr = &MRSSM::matrixHard_uu_suLglbaru_DR,
                               .ds = &MRSSM::matrixHard_uu_suLglbaru_DS,
                               .ds_res45 =
                                  &MRSSM::matrixHard_uu_suLglbaru_DS_res45},
                        .qqp = {.no_dr = &MRSSM::matrixHard_ud_suLglbard,
                                .dr = &MRSSM::matrixHard_ud_suLglbard_DR,
                                .ds = &MRSSM::matrixHard_ud_suLglbard_DS,
                                .ds_res45 =
                                   &MRSSM::matrixHard_ud_suLglbard_DS_res45},
                        .qqpbar =
                           {.no_dr = &MRSSM::matrixHard_udbar_suLglbardbar,
                            .dr = &MRSSM::matrixHard_udbar_suLglbardbar_DR,
                            .ds = &MRSSM::matrixHard_udbar_suLglbardbar_DS,
                            .ds_res45 =
                               &MRSSM::matrixHard_udbar_suLglbardbar_DS_res45}},
                     dS, dC, dS0);
                  break;
               default:
                  console->error(
                     "Process {} isn't implemented in the MRSSM at NLO",
                     rc.process);
                  return 1;
            } //channels
            break;
         } // MRSSM
         case Model::MSSM:
         {
            MSSM mssm(mssm_params);
            switch (channel) {
               case Process::pp_suLsuLdagger:
               case Process::pp_sqsqdagger:
               case Process::pp_sqsq_w_cc:
               case Process::pp_glgl:
               case Process::pp_suLsuR:
               case Process::pp_susu:
                  mssm_pair(channel, true, dS, dC, dS0);
                  break;
               case Process::pp_sqgl_w_cc:
                  squark_gluino(
                     mssm, mssm_params,
                     SquarkGluinoMEs<MSSM>{
                        .born = &MSSM::matrixTree_ug_suLgl,
                        .virt = &MSSM::matrixVirt_ug_suLgl,
                        .soft = &MSSM::matrixSoft_ug_suLglg_finite,
                        .hard_qg = &MSSM::matrixHard_ug_suLglg,
                        .gg = {.no_dr = &MSSM::matrixHard_gg_suLglubar,
                               .ds = &MSSM::matrixHard_gg_suLglubar_DS,
                               .ds_res45 =
                                  &MSSM::matrixHard_gg_suLglubar_DS_res45,
                               .ds_gl = &MSSM::matrixHard_gg_suLglubar_DSgl,
                               .ds_gl_res35 =
                                  &MSSM::matrixHard_gg_suLglubar_DSgl_res35},
                        .qqbar =
                           {.no_dr = &MSSM::matrixHard_uubar_suLglubar,
                            .dr = &MSSM::matrixHard_uubar_suLglubar_DR,
                            .ds = &MSSM::matrixHard_uubar_suLglubar_DS,
                            .ds_res45 =
                               &MSSM::matrixHard_uubar_suLglubar_DS_res45,
                            .dr_gl = &MSSM::matrixHard_uubar_suLglubar_DRgl,
                            .ds_gl = &MSSM::matrixHard_uubar_suLglubar_DSgl,
                            .ds_gl_res35 =
                               &MSSM::matrixHard_uubar_suLglubar_DSgl_res35},
                        .qpqpbar =
                           {.no_dr = &MSSM::matrixHard_ddbar_suLglubar,
                            .dr = &MSSM::matrixHard_ddbar_suLglubar_DR,
                            .ds = &MSSM::matrixHard_ddbar_suLglubar_DS,
                            .ds_res45 =
                               &MSSM::matrixHard_ddbar_suLglubar_DS_res45,
                            .dr_gl = &MSSM::matrixHard_ddbar_suLglubar_DRgl,
                            .ds_gl = &MSSM::matrixHard_ddbar_suLglubar_DSgl,
                            .ds_gl_res35 =
                               &MSSM::matrixHard_ddbar_suLglubar_DSgl_res35},
                        .qq = {.no_dr = &MSSM::matrixHard_uu_suLglu,
                               .dr = &MSSM::matrixHard_uu_suLglu_DR,
                               .ds = &MSSM::matrixHard_uu_suLglu_DS,
                               .ds_res45 =
                                  &MSSM::matrixHard_uu_suLglu_DS_res45},
                        .qqp = {.no_dr = &MSSM::matrixHard_ud_suLgld,
                                .dr = &MSSM::matrixHard_ud_suLgld_DR,
                                .ds = &MSSM::matrixHard_ud_suLgld_DS,
                                .ds_res45 =
                                   &MSSM::matrixHard_ud_suLgld_DS_res45},
                        .qqpbar =
                           {.no_dr = &MSSM::matrixHard_udbar_suLgldbar,
                            .dr = &MSSM::matrixHard_udbar_suLgldbar_DR,
                            .ds = &MSSM::matrixHard_udbar_suLgldbar_DS,
                            .ds_res45 =
                               &MSSM::matrixHard_udbar_suLgldbar_DS_res45}},
                     dS, dC, dS0);
                  break;
               default:
                  console->error(
                     "Process {} isn't implemented in the MSSM at NLO",
                     rc.process);
                  return 1;
               } // channels
            break;
         } // MSSM
         case Model::Sgluons:
         {
            const Sgluons sgluons(sgluon_params);
            if (channel == Process::pp_OO) {
               sgluon_pair(
                  sgluons, sgluon_params.mO,
                  SgluonPairMEs<Sgluons>{
                     .born_qqbar = &Sgluons::matrixTree_uubar_OO,
                     .born_gg = &Sgluons::matrixTree_gg_OO,
                     .virt_qqbar = &Sgluons::matrixVirt_uubar_OO,
                     .virt_gg = &Sgluons::matrixVirt_gg_OO,
                     .soft_qqbar = &Sgluons::matrixSoft_uubar_OOg_finite,
                     .soft_gg = &Sgluons::matrixSoft_gg_OOg_finite,
                     .hard_qqbar = &Sgluons::matrixHard_uubar_OOg,
                     .hard_gg = &Sgluons::matrixHard_gg_OOg,
                     .hard_gq = &Sgluons::matrixHard_gu_OOu,
                     .hard_gqbar = &Sgluons::matrixHard_gubar_OOubar},
                  true, dS, dC, dS0);
            } else {
               console->error("Process {} isn't implemented for Sgluons",
                              rc.process);
               return 1;
            }
            break;
         }
      }
      j["technical parameters"] = {
         {"dS", dS},
         {"dC", dC},
         {"WidthOverMass", rc.signed_width_over_mass()},
         {"scheme", to_string(rc.scheme)},
         {"loop_library",
          loop_functions::library_name(loop_functions::get_library())}};
      break;
   }
   }

   if (list_subprocesses) {
      return 0;
   }

   // the parts summed over the channels, then LO, NLO and K
   ChannelResult total;
   total.channel_name = "the sum over subprocesses";
   for (ChannelResult const &ch : allChannels) {
      xsec_to_json(j, ch);
      total.b += ch.b;
      if (order == Order::NLO) {
         for (auto [part, sum] : {std::pair{&ch.v, &total.v},
                                  {&ch.s, &total.s},
                                  {&ch.h, &total.h}}) {
            *sum = sum->value_or(std::array<double, 3>{0., 0., 0.}) +
                   part->value_or(std::array<double, 3>{0., 0., 0.});
         }
      }
   }
   if (order == Order::NLO && !total.v) {
      total.v = total.s = total.h = std::array<double, 3>{0., 0., 0.};
   }
   // with one subprocess the sum would repeat its block
   if (allChannels.size() > 1) {
      print_sum_to_terminal(total);
   }
   if (enable_born) {
      const Totals tot = totals(allChannels, order == Order::NLO && all_parts);
      print_to_terminal(tot);
      totals_to_json(j, tot);
   }
   std::optional<ScaleVariation> scales;
   if (vary_scales) {
      scales = scale_variation(
         allChannels, order == Order::NLO, rc.mu_r_factors, rc.mu_f_factors,
         [&](double factor) { return pdf->alphasQ(factor * muR); });
      print_to_terminal(*scales);
      scale_variation_to_json(j, *scales);
   }
   int exit_code = 0;
   if (rc.pdf_uncertainty) {
      std::vector<double> alphas_ratios;
      for (auto const &member : pdf_members) {
         alphas_ratios.push_back(member->alphasQ(muR) / pdf->alphasQ(muR));
      }
      try {
         const auto variation =
            pdf_variation(allChannels, order == Order::NLO, pdf->set(),
                          rc.mu_f_factors.size() - 1, alphas_ratios);
         print_to_terminal(variation);
         pdf_variation_to_json(j, variation);
         if (scales) {
            const auto total = total_uncertainty(*scales, variation);
            print_to_terminal(total, *scales);
            total_uncertainty_to_json(j, total);
         }
      } catch (std::runtime_error const &e) {
         // the central results are still valid: write them
         console->error("No PDF uncertainty: {}", e.what());
         exit_code = 1;
      }
   }
   std::cout << std::endl;

   // print out time statistics
   auto end = chrono::steady_clock::now();
   std::stringstream s;
   if (end - start > 1h) {
      s << chrono::duration_cast<chrono::hours>(end-start).count() << " hour(s), ";
   }
   if (end - start > 1min) {
      s << chrono::duration_cast<chrono::minutes>(end-start).count() %  60 << " minute(s) and ";
   }
   s << chrono::duration_cast<chrono::seconds>(end-start).count() % 60 << " second(s)";
   spdlog::get("console")->info("Calculation ended after {} ({:.1f} s)",
                                s.str(),
                                chrono::duration<double>(end - start).count());

   // metadata of the run. format_version 2: these entries and "totals"; 3: the
   // parts of a channel are born, virt, sc and hard (before: tree, virtual, SC
   // and HnonC), and each channel has an "id", its name for --subprocess
   j["format_version"] = 3;
   j["program"] = {{"name", RSymSQCD_NAME},
                   {"version", RSymSQCD_VERSION},
                   {"git revision", RSymSQCD_GIT_REVISION}};
   {
      const std::time_t now = std::time(nullptr);
      std::array<char, 32> date{};
      std::strftime(date.data(), date.size(), "%Y-%m-%dT%H:%M:%S%z",
                    std::localtime(&now));
      j["date"] = date.data();
   }
   j["units"] = "fb";
   j["settings"] = {{"precision",
                     {{"born", precision.born},
                      {"virt", precision.virt},
                      {"sc", precision.sc},
                      {"hard", precision.hard}}},
                    {"enabled",
                     {{"born", enable_born},
                      {"virt", enable_virt},
                      {"sc", enable_sc},
                      {"hard", enable_hard}}},
                    {"subprocess", subprocess},
                    {"processes", quadrature::number_of_processes()}};
   if (output_file.empty()) {
      return exit_code;
   }

   // the run card as read, after the --set overrides, with its own key names
   for (auto const &[section, keys] : pt) {
      for (auto const &[key, value] : keys) {
         j["card"][section][key] = value.data();
      }
   }

   // write results to JSON file (an existing file is overwritten)
   std::ofstream o(output_file);
   o << std::setw(3) << j << std::endl;
   if (!o) {
      console->error("JSON output can't be written to {}", output_file);
      return 1;
   }
   console->info("JSON output written to {}", output_file);

   return exit_code;
}

} // anonymous namespace

int main(int argc, char *argv[]) {
   try {
      return run(argc, argv);
   } catch (const po::error &e) {
      std::cerr << "Error: " << e.what() << " (see RSymSQCD --help)\n";
   } catch (const std::exception &e) {
      std::cerr << "Error: " << e.what() << '\n';
   }
   return 1;
}

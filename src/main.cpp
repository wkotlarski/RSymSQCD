#include "version.hpp"
#include "card.hpp"
#include "XSections/XSection_Tree.hpp"
#include "XSections/XSection_Virt.hpp"
#include "XSections/XSection_SC.hpp"
#include "XSections/XSection_HnonC.hpp"
#include "splitting_kernels.hpp"
#include "utils.hpp"

// models
#include "models/MSSM.hpp"
#include "models/MRSSM.hpp"
#include "models/Sgluons.hpp"

#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/ini_parser.hpp>
#include <boost/program_options.hpp>
#include "LHAPDF/LHAPDF.h"
#include <nlohmann/json.hpp>
#include "spdlog/spdlog.h"
#include "spdlog/sinks/stdout_color_sinks.h"
#include "spdlog/stopwatch.h"

#include <chrono>
#include <filesystem>
#include <functional>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <sstream>
#include <utility>
#include <vector>

using namespace std;
using namespace std::chrono_literals;
namespace po = boost::program_options;
using namespace std::placeholders;

template <class Model>
using HardME = double (Model::*)(double, DiagramSubtraction::Momenta const&) const;
template <class Model>
using Resonances = std::vector<std::pair<int, HardME<Model>>>;
using MRSSMResonances = Resonances<MRSSM>;

// diagram subtraction of an on-shell intermediate particle (mass, width) that
// decays into a final-state particle of mass final_mass and the emitted parton;
// none (DR) if it can't be on shell or the width is negative
template <class Model>
std::optional<DiagramSubtraction> diagram_subtraction(
   Model const& model, double mass, double width, double final_mass, Resonances<Model> const& resonances)
{
   if (mass <= final_mass || width < 0) {
      return std::nullopt;
   }
   DiagramSubtraction ds {mass, width, {}};
   for (auto const& [particle, numerator] : resonances) {
      ds.resonances.push_back(
         {particle, [&model, f = numerator](
                       double alphas, DiagramSubtraction::Momenta const &p) {
             return (model.*f)(alphas, p);
          }});
   }
   return ds;
}

// on-shell gluino in squark pair production
std::optional<DiagramSubtraction> mrssm_diagram_subtraction(
   MRSSM const& mrssm, MRSSMParameters const& params, MRSSMResonances const& resonances)
{
   return diagram_subtraction(mrssm, params.MassGlu, params.WidthGlu, params.MassSq, resonances);
}

// on-shell squark in gluino pair production
std::optional<DiagramSubtraction> mrssm_squark_diagram_subtraction(
   MRSSM const& mrssm, MRSSMParameters const& params, MRSSMResonances const& resonances)
{
   return diagram_subtraction(mrssm, params.MassSq, params.WidthSq, params.MassGlu, resonances);
}

// hard matrix elements of a squark-gluino channel in the schemes of
// generate_hard.wl: all diagrams, and DR/DS for an on-shell squark (in s45,
// decaying into the gluino p[3]) or an on-shell gluino (in s35, decaying into
// the squark p[2]); DS null if the channel has no such resonance, DR null if
// it isn't generated (gg: FORM fails in the physical polarization sums)
template <class Model>
struct SquarkGluinoHard {
   HardME<Model> no_dr;
   HardME<Model> dr {}, ds {}, ds_res45 {};
   HardME<Model> dr_gl {}, ds_gl {}, ds_gl_res35 {};
};

// the hard matrix element and the diagram subtraction for the masses: the
// heavier of the squark and the gluino can be on shell, DS for a width >= 0
template <class Model, class Parameters>
std::pair<HardME<Model>, std::optional<DiagramSubtraction>> squark_gluino_hard(
   Model const& model, Parameters const& params, SquarkGluinoHard<Model> const& h)
{
   using Result = std::pair<HardME<Model>, std::optional<DiagramSubtraction>>;
   auto dr = [](HardME<Model> f) {
      if (!f) {
         throw std::runtime_error("diagram removal isn't available for this channel: use WidthOverMass > 0 (diagram subtraction)");
      }
      return Result {f, std::nullopt};
   };
   if (params.MassSq > params.MassGlu && h.ds) {
      if (params.WidthSq < 0) {
         return dr(h.dr);
      }
      return {h.ds, diagram_subtraction(model, params.MassSq, params.WidthSq, params.MassGlu, {{3, h.ds_res45}})};
   }
   if (params.MassGlu > params.MassSq && h.ds_gl) {
      if (params.WidthGlu < 0) {
         return dr(h.dr_gl);
      }
      return {h.ds_gl, diagram_subtraction(model, params.MassGlu, params.WidthGlu, params.MassSq, {{2, h.ds_gl_res35}})};
   }
   return {h.no_dr, std::nullopt};
}

// the matrix elements of squark + gluino production at NLO: those of
// u g -> suL glbar (MRSSM) or u g -> suL gl (MSSM) and of the channels without a Born
template <class Model>
struct SquarkGluinoMEs {
   double (Model::*born)(double, double, double, int) const;
   double (Model::*virt)(double, double, double, double, int, int, double) const;
   double (Model::*soft)(double, double, double, double, double) const;
   HardME<Model> hard_qg;
   SquarkGluinoHard<Model> gg, qqbar, qpqpbar, qq, qqp, qqpbar;
};

// the matrix elements of sgluon pair production at NLO (the simplified model, and
// the pseudoscalar sgluon sigma_O in the MRSSM): q qbar and g g with a Born,
// g q and g qbar without; they contain the factor 1/2 of the identical sgluons
template <class Model>
struct SgluonPairMEs {
   double (Model::*born_qqbar)(double, double, double, int) const;
   double (Model::*born_gg)(double, double, double, int) const;
   double (Model::*virt_qqbar)(double, double, double, double, int, int, double) const;
   double (Model::*virt_gg)(double, double, double, double, int, int, double) const;
   double (Model::*soft_qqbar)(double, double, double, double, double) const;
   double (Model::*soft_gg)(double, double, double, double, double) const;
   HardME<Model> hard_qqbar, hard_gg, hard_gq, hard_gqbar;
};

int main(int argc, char* argv[]) {

   boost::program_options::positional_options_description p;
   p.add("card", -1);

   // program options
   boost::program_options::options_description desc("Allowed options");
   desc.add_options()
      ("help,h",    "produce help message")
      ("version,v", "display the version number")
      ("json-outputfile-name", po::value<string>(), "name of output file in JSON format")
      ("precision-born", po::value<int>() -> default_value(6), "")
      ("precision-virt", po::value<int>() -> default_value(4), "")
      // Cuhre's error estimate for S+HC is too small by up to ~10: with 5,
      // gu_suLsuLdaggeru for BMP2 is off by 4e-6 fb (40 sigma); with 6 by 6e-7 fb,
      // below the errors of the virtual and hard parts. 7 takes 10 times longer.
      ("precision-sc",   po::value<int>() -> default_value(6), "")
      ("precision-hard", po::value<int>() -> default_value(4), "")
      ("enable-born", po::value<bool>() -> default_value(true), "")
      ("enable-virt", po::value<bool>() -> default_value(true), "")
      ("enable-sc",   po::value<bool>() -> default_value(true), "")
      ("enable-hard", po::value<bool>() -> default_value(true), "")
      ("card,f", po::value<string>()->required(), "path to a run card")
      ("set", po::value<std::vector<string>>()->composing(),
       "override a run-card entry, \"section.key=value\" (e.g. --set masses.gluino=2500 or "
       "--set \"collider setup.sqrt_S=13.6e3\"); can be repeated, a later one wins")
      ("subprocess", po::value<string>() -> default_value(""), "")
      ("log-level", po::value<string>() -> default_value("info"), "")
   ;

   // verbosity of the integration routines
   boost::program_options::options_description verbosity("Integration verbosity");
   verbosity.add_options()
      ("verbosity-born", po::value<int>() -> default_value(0), "")
      ("verbosity-virt", po::value<int>() -> default_value(0), "")
      ("verbosity-sc",   po::value<int>() -> default_value(0), "")
      ("verbosity-hard", po::value<int>() -> default_value(0), "verbosity of hard collinear integration")
   ;
   desc.add(verbosity);

   boost::program_options::variables_map vm;
   boost::program_options::store(boost::program_options::command_line_parser(argc, argv).options(desc).positional(p).run(), vm);

   if (vm.count("help")) {
      cout << desc << '\n';
      return 0;
   }
   if (vm.count("version")) {
      std::cout << "RSymSQCD" << ' ' << RSymSQCD_VERSION << std::endl;
      return 0;
   }

   boost::program_options::notify(vm);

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

   string card = vm["card"].as<string>();
   string subprocess = vm["subprocess"].as<string>();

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

   enum class Order {LO, NLO/*, NLO+NLL*/};
   Order order;
   if (pt.get<string>("process.order") == "LO") {
      order = Order::LO;
   }
   else if (pt.get<string>("process.order") == "NLO") {
      order = Order::NLO;
   }
   else {
      std::cerr << "Error: Unknown order \"" << pt.get<string>("process.order") << "\". Allowed values are LO and NLO. Please check the input card.\n";
      return 1;
   }

   enum class Model {
       MRSSM,
       MSSM,
       Sgluons
   };

   MSSMParameters mssm_params{};
   MRSSMParameters mrssm_params{};
   SgluonParameters sgluon_params{};
   Model model;
   if (pt.get<string>("process.model") == "MRSSM") {
      model = Model::MRSSM;
      mrssm_params.MassTop = pt.get<double>("masses.top");
      mrssm_params.MassGlu = pt.get<double>("masses.gluino");
      mrssm_params.MasssigmaO = pt.get<double>("masses.pseudoscalar_sgluon");
      mrssm_params.MassSq = pt.get<double>("masses.squarks");
      mrssm_params.eta_sign = pt.get<int>("technical parameters.eta_sign", -1);
      mrssm_params.delta = pt.get<double>("technical parameters.delta", 0.);
      mrssm_params.WidthGlu = pt.get<double>("technical parameters.WidthOverMass", -1.) * mrssm_params.MassGlu;
      mrssm_params.WidthSq = pt.get<double>("technical parameters.WidthOverMass", -1.) * mrssm_params.MassSq;
   }
   else if (pt.get<string>("process.model") == "MSSM") {
      model = Model::MSSM;
      mssm_params.MassTop = pt.get<double>("masses.top");
      mssm_params.MassGlu = pt.get<double>("masses.gluino");
      mssm_params.MassSq = pt.get<double>("masses.squarks");
      mssm_params.eta_sign = pt.get<int>("technical parameters.eta_sign", -1);
      mssm_params.delta = pt.get<double>("technical parameters.delta", 0.);
      mssm_params.WidthGlu = pt.get<double>("technical parameters.WidthOverMass", -1.) * mssm_params.MassGlu;
      mssm_params.WidthSq = pt.get<double>("technical parameters.WidthOverMass", -1.) * mssm_params.MassSq;
   }
   else if (pt.get<string>("process.model") == "Sgluons") {
      sgluon_params.mO = pt.get<double>("masses.sgluon");
      sgluon_params.mt = pt.get<double>("masses.top");
      model = Model::Sgluons;
   }
   else {
      std::cerr << "\nError: Model " << pt.get<string>("process.model") << " not implemented\n\n";
      return 1;
   }

   enum class Process {
       pp_OO,
       pp_suLsuR,
       pp_sqLsqR,
       pp_sqLsqR_w_cc,
       pp_suLsuLdagger,
       pp_sqsqdagger,
       pp_glglbar,
       pp_sqgl_w_cc
   };

   Process channel;
   if (pt.get<string>("process.process") == "pp_suLsuR") {
      channel = Process::pp_suLsuR;
   }
   else if (pt.get<string>("process.process") == "pp_sqLsqR") {
      channel = Process::pp_sqLsqR;
   }
   else if (pt.get<string>("process.process") == "pp_sqLsqR+cc") {
      channel = Process::pp_sqLsqR_w_cc;
   }
   else if (pt.get<string>("process.process") == "pp_suLsuLdagger") {
      channel = Process::pp_suLsuLdagger;
   }
   else if (pt.get<string>("process.process") == "pp_sqsqdagger") {
      channel = Process::pp_sqsqdagger;
   }
   else if (pt.get<string>("process.process") == "pp_OO") {
      channel = Process::pp_OO;
   }
   else if (pt.get<string>("process.process") == "pp_glglbar") {
      channel = Process::pp_glglbar;
   }
   else if (pt.get<string>("process.process") == "pp_sqgl+cc") {
      channel = Process::pp_sqgl_w_cc;
   }
   else {
      cerr << "Error: Process not implemented\n";
      return 1.;
   }

   nlohmann::json j;
   j["process"] = pt.get<string>("process.process");
   j["sqrt(S)"] = pt.get<double>("collider setup.sqrt_S");
   j["mu_r"] = pt.get<double>("collider setup.mu_r");
   j["mu_f"] = pt.get<double>("collider setup.mu_f");
   j["pdf"] = pt.get<string>("collider setup.pdf");
   switch (model) {
      case Model::MRSSM:
         j["masses"] = {
            {"gluino", pt.get<double>("masses.gluino")},
            {"pseudoscalar sgluon", pt.get<double>("masses.pseudoscalar_sgluon")},
            {"top", pt.get<double>("masses.top")},
            {"squarks", pt.get<double>("masses.squarks")}
         };
         break;
      case Model::MSSM:
         j["masses"] = {{"gluino", pt.get<double>("masses.gluino")},
                        {"top", pt.get<double>("masses.top")},
                        {"squarks", pt.get<double>("masses.squarks")}};
         break;
      case Model::Sgluons:
         j["masses"] = {
            {"sgluon", pt.get<double>("masses.sgluon")},
            {"top",    pt.get<double>("masses.top")}
         };
         break;
   }

   // set PDFs
   LHAPDF::setVerbosity(0);
   std::unique_ptr<LHAPDF::PDF> pdf(LHAPDF::mkPDF(pt.get<std::string>("collider setup.pdf")));
   stringstream ss;
   ss << "Using " << pdf->set().name() << " PDF set, member #" << pdf->memberID()
      << ", version " << pdf->dataversion() << "; LHAPDF ID = " << pdf->lhapdfID();
   console->info(ss.str());

   // parameters used by both LO and NLO calculations
   const double muR = pt.get<double>("collider setup.mu_r");
   const double muF = pt.get<double>("collider setup.mu_f");

   XSectionParameters parameters;
   parameters.sqrtS = pt.get<double>("collider setup.sqrt_S");
   parameters.muR =  muR;
   parameters.muF =  muF;
   parameters.pdf = pdf.get();

   const int born_verbosity = vm["verbosity-born"].as<int>();
   const int born_precision = vm["precision-born"].as<int>();
   const int virt_verbosity = vm["verbosity-virt"].as<int>();
   const int virt_precision = vm["precision-virt"].as<int>();
   const int sc_verbosity = vm["verbosity-sc"].as<int>();
   const int sc_precision = vm["precision-sc"].as<int>();
   const int hard_verbosity = vm["verbosity-hard"].as<int>();
   const int hard_precision = vm["precision-hard"].as<int>();

   auto start = chrono::steady_clock::now();

   std::vector<ChannelResult> allChannels;

   spdlog::stopwatch sw;
   switch (order) {
      case Order::LO:
      {
      // sgluon pair production at LO with the sgluon mass m (pp_OO)
      auto sgluon_pair_lo = [&](auto const& model, const double m, auto born_qqbar, auto born_gg) {
         std::vector<std::array<int, 3>> flav {};
         for (int i : {1, 2, 3, 4, 5}) {
            flav.push_back({i, -i, 2});
         }
         const std::vector<std::pair<std::string, std::vector<std::array<int, 3>>>> channels {
            {"qqbar->OO", flav}, {"gg->OO", {{21, 21, 1}}}};
         for (auto const& [name, fl] : channels) {
            XSection_Tree tree(
               parameters, m, m,
               std::bind(name == "gg->OO" ? born_gg : born_qqbar, &model, _1, _2, _3, _4),
               fl, born_precision, born_verbosity
            );
            ChannelResult chan;
            chan.channel_name = name;
            if(enable_born) chan.b = tree.integrate();
            print_to_terminal(chan);
            allChannels.push_back(std::move(chan));
         }
      };
      switch(model) {
         case Model::MRSSM:
         {
            const MRSSM mrssm(mrssm_params);
            switch(channel) {
               case Process::pp_suLsuR:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  {
                     std::vector<std::array<int, 3>> flav {{2,2,1}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4),
                        flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "uu->suLsuR";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_suLsuLdagger:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  {
                     std::vector<std::array<int, 3>> flav {{2, -2, 2}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "uubar->suLsuL*";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 3, 4, 5}) {
                        flav.push_back({i,-i, 2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "ddbar->suLsuL*";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     std::vector<std::array<int, 3>> flav {{21, 21, 1}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gg->suLsuL*";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_sqLsqR_w_cc:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        flav.push_back({ i,  i, 1});
                        flav.push_back({-i, -i, 1});
                        for (int j : {1, 2, 3, 4, 5}) {
                           if (j>=i) continue;
                           flav.push_back({ i,  j, 2});
                           flav.push_back({-i, -j, 2});
                        }
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qq->sqLsqR+cc";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_sqLsqR:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        flav.push_back({ i,  i, 1});
                        for (int j : {1, 2, 3, 4, 5}) {
                           if (j>=i) continue;
                           flav.push_back({ i,  j, 2});
                        }
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qq->sqLsqR";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_sqsqdagger:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        flav.push_back({i, -i, 4});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qqbar->sqsq*";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        for (int j : {1, 2, 3, 4, 5}) {
                           if (j==i) continue;
                           // L and R squarks x the two beams (t channel only)
                           flav.push_back({i, -j, 2*2});
                        }
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_udbar_suLsdLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qq'bar->sqsq'*";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        // 4 (squark flavours) * 2 (pp symmetry) * 2 (L and R squarks)
                        flav.push_back({i, -i, 2*4*2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "ddbar->sq'sq'*";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     // 5 squark flavours * (L + R)
                     std::vector<std::array<int, 3>> flav {{21, 21, 2*5}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gg->sqsq*";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               // the pseudoscalar sgluon sigma_O (mass m_O)
               case Process::pp_OO:
                  sgluon_pair_lo(mrssm, mrssm_params.MasssigmaO,
                     &MRSSM::matrixTree_uubar_sigmaOsigmaO, &MRSSM::matrixTree_gg_sigmaOsigmaO);
                  break;
               case Process::pp_glglbar:
               {
                  const double m = pt.get<double>("masses.gluino");
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        flav.push_back({i, -i, 2});
                     }
                     XSection_Tree tree(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixTree_uubar_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qqbar->gluglubar";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     std::vector<std::array<int, 3>> flav {{21, 21, 1}};
                     XSection_Tree tree(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixTree_gg_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gg->gluglubar";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_sqgl_w_cc:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.gluino");
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1,2,3,4,5}) {
                        flav.push_back({i, 21, 2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_ug_suLglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qg->sqLglbar";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1,2,3,4,5}) {
                        flav.push_back({i, 21, 2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_ug_suLglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qg->sqRgl";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {-1,-2,-3,-4,-5}) {
                        flav.push_back({i, 21, 2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_ug_suLglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qbarg->sqLdaggergl";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {-1, -2, -3, -4, -5}) {
                        flav.push_back({i, 21, 2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_ug_suLglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qbarg->sqRdaggerglbar";
                     if(enable_born) chan.b = tree.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
               }
               default:
                  break;
            } // end of process block
            break;
         }
         case Model::MSSM:
            break;
         case Model::Sgluons:
         {
            const Sgluons sgluons(sgluon_params);
            if (channel == Process::pp_OO) {
               sgluon_pair_lo(sgluons, sgluon_params.mO, &Sgluons::matrixTree_uubar_OO, &Sgluons::matrixTree_gg_OO);
            }
            break;
         }
      } // end of model block
      break;
      } // end of LO block
      case Order::NLO: {
      const double dS = pt.get<double>("technical parameters.dS", 1e-5);
      // for the matrix elements that are regular in the limit dS -> 0 because the phase space parametrization
      // fails if we are exactly on the threshold
      constexpr double dS0 = 1e-9;
      const double dC = pt.get<double>("technical parameters.dC", 1e-6);
      spdlog::get("console")->info("Using phase space slicing parameters δS={0} and δC={1}", dS, dC);
      if (dC > dS) {
         spdlog::get("console")->warn("Warning: δC should be always << than δS");
      }
      const double delta = pt.get<double>("technical parameters.delta", 0.);
      const int eta_sign = pt.get<double>("technical parameters.eta_sign", -1);
      // squark + gluino at NLO in a model (MRSSM, MSSM) with its matrix elements
      auto squark_gluino_nlo = [&](auto const& model, auto const& params, auto const& mes) {
         using Model = std::decay_t<decltype(model)>;
         // squark (particle 3) + gluino (particle 4). The matrix
         // elements are those of u g -> suL glbar (+X) (suL gl in the MSSM); u g -> suR gl
         // has the same (factor 2 = nLR in the flavour weights). The
         // charge-conjugate processes have the same matrix elements
         // but antiquarks for quarks in the initial state: their own
         // flavour entries, except for q qbar (and g g), where CP maps
         // the conjugate onto the same initial state with the beams
         // swapped. A factor 2 for the swapped beams where the two
         // partons differ.
         constexpr int nLR = 2;
         const double msq = params.MassSq;
         const double mgl = params.MassGlu;
         auto born = std::bind(mes.born, &model, _1, _2, _3, _4);
         // XSection_SC and XSection_HnonC for a channel without a Born (a
         // leg without a kernel gets Pqg without a Born: XSection_SC
         // integrates the diagonal kernels Pqq and Pgg even then)
         auto real_channel = [&](std::string const& name, std::vector<std::array<int, 3>> const& flav,
                                 std::optional<SplittingKernel> kernel1, std::optional<SplittingKernel> kernel2,
                                 SquarkGluinoHard<Model> const& hard) {
            ChannelResult chan;
            chan.channel_name = name;
            if (kernel1 || kernel2) {
               using Born = std::optional<std::function<double(double, double, double, int)>>;
               XSection_SC sc(
                  parameters, msq, mgl,
                  std::nullopt,
                  0., dC,
                  flav,
                  {{
                     {kernel1.value_or(SplittingKernel::Pqg), kernel1 ? Born(born) : Born()},
                     {kernel2.value_or(SplittingKernel::Pqg), kernel2 ? Born(born) : Born()}
                  }},
                  sc_precision, sc_verbosity
               );
               if(enable_sc) chan.s = sc.integrate();
            }
            auto [f, ds] = squark_gluino_hard(model, params, hard);
            XSection_HnonC hc(
               parameters, msq, mgl,
               std::bind(f, &model, _1, _2),
               dS0, dC,
               flav,
               hard_precision, hard_verbosity,
               ds
            );
            if(enable_hard) chan.h = hc.integrate(chan.s);
            print_to_terminal(chan);
            allChannels.push_back(std::move(chan));
         };
         // qg > sq gl (+g)
         if (subprocess == "" || subprocess == "qg_sqgl") {
            std::vector<std::array<int, 3>> flav {};
            for (int i : {1, 2, 3, 4, 5}) {
               flav.push_back({i, 21, 2*nLR});
               flav.push_back({-i, 21, 2*nLR});
            }
            XSection_Tree tree(parameters, msq, mgl, born, flav, born_precision, born_verbosity);
            XSection_Virt virt(
               parameters, msq, mgl,
               std::bind(mes.virt, &model, _1, _2, _3, _4, _5, _6, _7),
               flav,
               virt_precision, virt_verbosity
            );
            XSection_SC sc(
               parameters, msq, mgl,
               std::bind(mes.soft, &model, _1, _2, _3, _4, _5),
               dS, dC,
               flav,
               {{{SplittingKernel::Pqq, born}, {SplittingKernel::Pgg, born}}},
               sc_precision, sc_verbosity
            );
            XSection_HnonC hc(
               parameters, msq, mgl,
               std::bind(mes.hard_qg, &model, _1, _2),
               dS, dC,
               flav,
               hard_precision, hard_verbosity
            );
            ChannelResult chan;
            chan.channel_name = "qg->sqgl(+g)";
            if(enable_born) chan.b = tree.integrate();
            if(enable_virt) chan.v = virt.integrate();
            if(enable_sc) chan.s = sc.integrate();
            if(enable_hard) chan.h = hc.integrate();
            print_to_terminal(chan);
            allChannels.push_back(std::move(chan));
         }
         // gg > sq gl qbar: either gluon splits into the quark of the Born
         if (subprocess == "" || subprocess == "gg_sqglqbar") {
            real_channel("gg->sqglqbar", {{21, 21, 5*2*nLR}}, SplittingKernel::Pqg, SplittingKernel::Pqg,
               mes.gg);
         }
         // q qbar > sq gl qbar (the squark of the flavour of q): the
         // antiquark emits the gluon of the Born
         if (subprocess == "" || subprocess == "qqbar_sqglqbar") {
            std::vector<std::array<int, 3>> flav {};
            for (int i : {1, 2, 3, 4, 5}) {
               flav.push_back({i, -i, 2*2*nLR});
            }
            real_channel("qqbar->sqglqbar", flav, std::nullopt, SplittingKernel::Pgq,
               mes.qqbar);
         }
         // q' qbar' > sq gl qbar with a squark of one of the 4 other
         // flavours: no collinear singularity
         if (subprocess == "" || subprocess == "qpqpbar_sqglqbar") {
            std::vector<std::array<int, 3>> flav {};
            for (int i : {1, 2, 3, 4, 5}) {
               flav.push_back({i, -i, 4*2*2*nLR});
            }
            real_channel("q'q'bar->sqglqbar", flav, std::nullopt, std::nullopt,
               mes.qpqpbar);
         }
         // q q > sq gl q: either quark emits the gluon of the Born
         if (subprocess == "" || subprocess == "qq_sqglq") {
            std::vector<std::array<int, 3>> flav {};
            for (int i : {1, 2, 3, 4, 5}) {
               flav.push_back({i, i, nLR});
               flav.push_back({-i, -i, nLR});
            }
            real_channel("qq->sqglq", flav, SplittingKernel::Pgq, SplittingKernel::Pgq,
               mes.qq);
         }
         // q q' > sq gl q' and q qbar' > sq gl qbar' (q != q', the
         // squark of the flavour of q): q' (qbar') emits the gluon of the Born
         if (subprocess == "" || subprocess == "qqp_sqglqp") {
            std::vector<std::array<int, 3>> flav {};
            for (int i : {1, 2, 3, 4, 5}) {
               for (int j : {1, 2, 3, 4, 5}) {
                  if (i != j) {
                     flav.push_back({i, j, 2*nLR});
                     flav.push_back({-i, -j, 2*nLR});
                  }
               }
            }
            real_channel("qq'->sqglq'", flav, std::nullopt, SplittingKernel::Pgq,
               mes.qqp);
         }
         if (subprocess == "" || subprocess == "qqpbar_sqglqpbar") {
            std::vector<std::array<int, 3>> flav {};
            for (int i : {1, 2, 3, 4, 5}) {
               for (int j : {1, 2, 3, 4, 5}) {
                  if (i != j) {
                     flav.push_back({i, -j, 2*nLR});
                     flav.push_back({-i, j, 2*nLR});
                  }
               }
            }
            real_channel("qq'bar->sqglq'bar", flav, std::nullopt, SplittingKernel::Pgq,
               mes.qqpbar);
         }
      };
      // sgluon pair production at NLO with the sgluon mass m1 (pp_OO)
      auto sgluon_pair_nlo = [&](auto const& model, const double m1, auto const& mes) {
         auto born_qqbar = std::bind(mes.born_qqbar, &model, _1, _2, _3, _4);
         auto born_gg = std::bind(mes.born_gg, &model, _1, _2, _3, _4);
         // a channel with a Born: tree, virtual, soft and collinear, hard
         auto born_channel = [&](std::string const& name, std::vector<std::array<int, 3>> const& flav,
                                 auto const& born, auto virt, auto soft, SplittingKernel kernel, auto hard) {
            XSection_Tree tree(parameters, m1, m1, born, flav, born_precision, born_verbosity);
            XSection_Virt virt_xs(
               parameters, m1, m1, std::bind(virt, &model, _1, _2, _3, _4, _5, _6, _7), flav,
               virt_precision, virt_verbosity
            );
            XSection_SC sc(
               parameters, m1, m1, std::bind(soft, &model, _1, _2, _3, _4, _5), dS, dC, flav,
               {{{kernel, born}, {kernel, born}}},
               sc_precision, sc_verbosity
            );
            XSection_HnonC hc(
               parameters, m1, m1, std::bind(hard, &model, _1, _2), dS, dC, flav,
               hard_precision, hard_verbosity
            );
            ChannelResult chan;
            chan.channel_name = name;
            if(enable_born) chan.b = tree.integrate();
            if(enable_virt) chan.v = virt_xs.integrate();
            if(enable_sc) chan.s = sc.integrate();
            if(enable_hard) chan.h = hc.integrate();
            print_to_terminal(chan);
            allChannels.push_back(std::move(chan));
         };
         if (subprocess == "" || subprocess == "qqbar_OO") {
            std::vector<std::array<int, 3>> flav {};
            for (int i : {1, 2, 3, 4, 5}) {
               flav.push_back({i, -i, 2});
            }
            born_channel("qqbar->OO(+g)", flav, born_qqbar,
               mes.virt_qqbar, mes.soft_qqbar,
               SplittingKernel::Pqq, mes.hard_qqbar);
         }
         if (subprocess == "" || subprocess == "gg_OO") {
            born_channel("gg->OO(+g)", {{21, 21, 1}}, born_gg,
               mes.virt_gg, mes.soft_gg,
               SplittingKernel::Pgg, mes.hard_gg);
         }
         // g q > O O q and g qbar > O O qbar: collinear q -> g from the
         // gluon (Born q qbar) and g from the quark (Born g g)
         for (int sign : {1, -1}) {
            const std::string name = sign == 1 ? "gq_OOq" : "gqbar_OOqbar";
            if (subprocess != "" && subprocess != name) {
               continue;
            }
            std::vector<std::array<int, 3>> flav {};
            for (int i : {1, 2, 3, 4, 5}) {
               flav.push_back({21, sign*i, 2});
            }
            XSection_SC sc(
               parameters, m1, m1, std::nullopt, 0., dC, flav,
               {{{SplittingKernel::Pqg, born_qqbar}, {SplittingKernel::Pgq, born_gg}}},
               sc_precision, sc_verbosity
            );
            XSection_HnonC hc(
               parameters, m1, m1,
               std::bind(sign == 1 ? mes.hard_gq : mes.hard_gqbar, &model, _1, _2),
               dS0, dC, flav,
               hard_precision, hard_verbosity
            );
            ChannelResult chan;
            chan.channel_name = sign == 1 ? "gq->OOq" : "gqbar->OOqbar";
            if(enable_sc) chan.s = sc.integrate();
            if(enable_hard) chan.h = hc.integrate();
            print_to_terminal(chan);
            allChannels.push_back(std::move(chan));
         }
      };
      switch(model) {
         case Model::MRSSM:
         {
            const MRSSM mrssm(mrssm_params);
            switch(channel) {
               case Process::pp_suLsuR:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  // uu > suL suR (+g) process
                  if( subprocess == "" ) {
                     const std::vector<std::array<int, 3>> flav {{2, 2, 1}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        // same ME as in the MSSM
                        std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4),
                        flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_uu_suLsuRg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_uu_suLsuRg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC,
                        flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "uu->suLsuR(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  // gu > suL suR ubar process
                  if (subprocess == "gu_suLsuRubar" || subprocess == "" ) {
                     const std::vector<std::array<int, 3>> flav {{21, 2, 2}};
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC,
                        flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::nullopt}
                        }},
                        sc_precision, sc_verbosity
                     );
                     auto f =
                        mrssm_params.MassGlu < mrssm_params.MassSq
                           ? &MRSSM::matrixHard_gu_suLsuRubar
                              : (mrssm_params.WidthGlu < 0 ? &MRSSM::matrixHard_gu_suLsuRubar_DR : &MRSSM::matrixHard_gu_suLsuRubar_DS);
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC,
                        flav,
                        hard_precision, hard_verbosity,
                        mrssm_diagram_subtraction(mrssm, mrssm_params, {{2, &MRSSM::matrixHard_gu_suLsuRubar_DS_res35}, {3, &MRSSM::matrixHard_gu_suLsuRubar_DS_res45}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gu->suLsuRubar";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_sqLsqR:
               {
                  // qq > sqL sqR (+g) process
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        flav.push_back({i,  i, 1});
                        for (int j : {1, 2, 3, 4, 5}) {
                           if (j>=i) continue;
                           flav.push_back({i,  j, 2});
                        }
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_uu_suLsuRg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );

                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_uu_suLsuRg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qq->sqLsqR(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  // gq > sqL sqR qbar process
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for(int el : {1, 2, 3, 4, 5}) flav.push_back({21, el, 5});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC,
                        flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::nullopt}
                        }},
                        sc_precision, sc_verbosity
                     );
                     auto f =
                        mrssm_params.MassGlu < mrssm_params.MassSq
                           ? &MRSSM::matrixHard_gu_suLsuRubar
                              : (mrssm_params.WidthGlu < 0 ? &MRSSM::matrixHard_gu_suLsuRubar_DR : &MRSSM::matrixHard_gu_suLsuRubar_DS);
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC,
                        flav,
                        hard_precision, hard_verbosity,
                        mrssm_diagram_subtraction(mrssm, mrssm_params, {{2, &MRSSM::matrixHard_gu_suLsuRubar_DS_res35}, {3, &MRSSM::matrixHard_gu_suLsuRubar_DS_res45}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gq->sqLsqRqbar";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_sqLsqR_w_cc:
               {
                  // qq > sqL sqR (+g) process
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  if( subprocess == "" ) {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        flav.push_back({ i,  i, 1});
                        flav.push_back({-i, -i, 1});
                        for (int j : {1, 2, 3, 4, 5}) {
                           if (j>=i) continue;
                           flav.push_back({ i,  j, 2});
                           flav.push_back({-i, -j, 2});
                        }
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_uu_suLsuRg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );

                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_uu_suLsuRg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qq->sqLsqR(+g)+cc";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  // gq > sqL sqR qbar process
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for(int el : {1, -1, 2, -2, 3, -3, 4, -4, 5, -5}) flav.push_back({21, el, 2*5});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC,
                        flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_uu_suLsuR, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::nullopt}
                        }},
                        sc_precision, sc_verbosity
                     );
                     auto f =
                        mrssm_params.MassGlu < mrssm_params.MassSq
                           ? &MRSSM::matrixHard_gu_suLsuRubar
                              : (mrssm_params.WidthGlu < 0 ? &MRSSM::matrixHard_gu_suLsuRubar_DR : &MRSSM::matrixHard_gu_suLsuRubar_DS);
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC,
                        flav,
                        hard_precision, hard_verbosity,
                        mrssm_diagram_subtraction(mrssm, mrssm_params, {{2, &MRSSM::matrixHard_gu_suLsuRubar_DS_res35}, {3, &MRSSM::matrixHard_gu_suLsuRubar_DS_res45}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gq->sqLsqRqbar+cc";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_suLsuLdagger:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  if (subprocess == "" || subprocess == "uubar_suLsuLdagger") {
                     std::vector<std::array<int, 3>> flav {{2, -2, 2}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_uubar_suLsuLdaggerg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_uubar_suLsuLdaggerg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC,
                        flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "uubar->suLsuL*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  if (subprocess == "" || subprocess == "ddbar_suLsuLdagger") {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 3, 4, 5}) {
                        flav.push_back({i, -i, 2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_ddbar_suLsuLdaggerg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_ddbar_suLsuLdaggerg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qqbar->suLsuL*(+g), q!=u";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  if (subprocess == "" || subprocess == "gg_suLsuLdagger") {
                     std::vector<std::array<int, 3>> flav {{21, 21, 1}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_gg_suLsuLdaggerg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pgg, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgg, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_gg_suLsuLdaggerg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gg->suLsuL*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  if (subprocess == "" || subprocess == "gq_suLsuLdaggerq") {
                     std::vector<std::array<int, 3>> flav {};
                     for( int el : { 1, 3, 4, 5}) flav.push_back({21, el, 2});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_gd_suLsuLdaggerd, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gq->suLsuL*q";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  if (subprocess == "" || subprocess == "gqbar_suLsuLdaggerqbar") {
                     std::vector<std::array<int, 3>> flav {};
                     for( int el : { -1, -3, -4, -5}) flav.push_back({21, el, 2});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_gdbar_suLsuLdaggerdbar, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gqbar->suLsuL*qbar";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  // g u > suL suLdagger
                  if( subprocess == "gu_suLsuLdaggeru" || subprocess == "" ) {
                     std::vector<std::array<int, 3>> flav {};
                     for( int el : { 2 }) flav.push_back({21, el, 2});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     auto f =
                        mrssm_params.MassGlu < mrssm_params.MassSq
                           ? &MRSSM::matrixHard_gu_suLsuLdaggeru
                              : (mrssm_params.WidthGlu < 0 ? &MRSSM::matrixHard_gu_suLsuLdaggeru_DR : &MRSSM::matrixHard_gu_suLsuLdaggeru_DS);
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity,
                        mrssm_diagram_subtraction(mrssm, mrssm_params, {{3, &MRSSM::matrixHard_gu_suLsuLdaggeru_DS_res45}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gu->suLsuL*u";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  // g ubar > suL suLdagger
                  if( subprocess == "gubar_suLsuLdaggerubar" || subprocess == "" ) {
                     std::vector<std::array<int, 3>> flav {};
                     for( int el : { -2 }) flav.push_back({21, el, 2});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     auto f =
                        mrssm_params.MassGlu < mrssm_params.MassSq
                           ? &MRSSM::matrixHard_gubar_suLsuLdaggerubar
                              : (mrssm_params.WidthGlu < 0 ? &MRSSM::matrixHard_gubar_suLsuLdaggerubar_DR : &MRSSM::matrixHard_gubar_suLsuLdaggerubar_DS);
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity,
                        mrssm_diagram_subtraction(mrssm, mrssm_params, {{2, &MRSSM::matrixHard_gubar_suLsuLdaggerubar_DS_res35}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gubar->suLsuL*ubar";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_sqsqdagger:
               {
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        flav.push_back({i, -i, 4});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_uubar_suLsuLdaggerg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_uubar_suLsuLdaggerg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC,
                        flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qqbar->sqsq*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  // q qbar' > sq sq'* (+g): u dbar -> suL sdL* and suR sdR*, only
                  // the t-channel gluino (weight 2 for L/R, 2 for the beams)
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        for (int j : {1, 2, 3, 4, 5}) {
                           if (j==i) continue;
                           flav.push_back({i, -j, 2*2});
                        }
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_udbar_suLsdLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_udbar_suLsdLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_udbar_suLsdLdaggerg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_udbar_suLsdLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_udbar_suLsdLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_udbar_suLsdLdaggerg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC,
                        flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qq'bar->sqsq'*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        // 4 (squark flavours) * 2 (pp symmetry) * 2 (L and R squarks)
                        flav.push_back({i,-i, 2*4*2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_ddbar_suLsuLdaggerg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_ddbar_suLsuLdaggerg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qqbar->sq'sq'*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  {
                     // 5 squark flavours * L and R
                     std::vector<std::array<int, 3>> flav {{21, 21, 2*5}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_gg_suLsuLdaggerg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pgg, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgg, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_gg_suLsuLdaggerg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gg->sqsq*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  {
                     std::vector<std::array<int, 3>> flav {};
                     for(int el : { 1, -1, 2, -2, 3, -3, 4, -4, 5, -5}) flav.push_back({21, el, 2*2*4 /* initial state permutation x L+R squarks x 4-squark flavours */});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        dS0, dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_gd_suLsuLdaggerd, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gq->sq'sq'*(+X)";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  // g q > sq sqdagger
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for( int el : { 1, -1, 2, -2, 3, -3, 4, -4, 5, -5 }) flav.push_back({21, el, 2*2});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        dS0, dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     auto f =
                        mrssm_params.MassGlu < mrssm_params.MassSq
                           ? &MRSSM::matrixHard_gu_suLsuLdaggeru
                              : (mrssm_params.WidthGlu < 0 ? &MRSSM::matrixHard_gu_suLsuLdaggeru_DR : &MRSSM::matrixHard_gu_suLsuLdaggeru_DS);
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity,
                        mrssm_diagram_subtraction(mrssm, mrssm_params, {{3, &MRSSM::matrixHard_gu_suLsuLdaggeru_DS_res45}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gq->sqsq*(+X)";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  // g q > sq sq'* q' (Born q qbar', the gluon splitting into q' qbar'):
                  // g u -> suL sdL* d, an on-shell gluino in s45 (u g -> suL gl, gl -> sdL* d)
                  {
                     std::vector<std::array<int, 3>> flav {};
                     for( int el : { 1, -1, 2, -2, 3, -3, 4, -4, 5, -5 }) flav.push_back({21, el, 2*2*4 /* initial state permutation x L+R squarks x 4 flavours of q' */});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        dS0, dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_udbar_suLsdLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::nullopt}
                        }},
                        sc_precision, sc_verbosity
                     );
                     auto f =
                        mrssm_params.MassGlu < mrssm_params.MassSq
                           ? &MRSSM::matrixHard_gu_suLsdLdaggerd
                              : (mrssm_params.WidthGlu < 0 ? &MRSSM::matrixHard_gu_suLsdLdaggerd_DR : &MRSSM::matrixHard_gu_suLsdLdaggerd_DS);
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity,
                        mrssm_diagram_subtraction(mrssm, mrssm_params, {{3, &MRSSM::matrixHard_gu_suLsdLdaggerd_DS_res45}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gq->sqsq'*(+X)+h.c.";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               // the pseudoscalar sgluon sigma_O (mass m_O)
               case Process::pp_OO:
                  sgluon_pair_nlo(mrssm, mrssm_params.MasssigmaO, SgluonPairMEs<MRSSM> {
                     &MRSSM::matrixTree_uubar_sigmaOsigmaO, &MRSSM::matrixTree_gg_sigmaOsigmaO,
                     &MRSSM::matrixVirt_uubar_sigmaOsigmaO, &MRSSM::matrixVirt_gg_sigmaOsigmaO,
                     &MRSSM::matrixSoft_uubar_sigmaOsigmaOg_finite, &MRSSM::matrixSoft_gg_sigmaOsigmaOg_finite,
                     &MRSSM::matrixHard_uubar_sigmaOsigmaOg, &MRSSM::matrixHard_gg_sigmaOsigmaOg,
                     &MRSSM::matrixHard_gu_sigmaOsigmaOu, &MRSSM::matrixHard_gubar_sigmaOsigmaOubar});
                  break;
               case Process::pp_glglbar:
               {
                  // Dirac gluino pair, the squarks degenerate and the quarks
                  // massless, so that the uubar and gu MEs serve all flavours
                  const double m = pt.get<double>("masses.gluino");
                  std::vector<std::array<int, 3>> flav_qqbar {};
                  for (int i : {1, 2, 3, 4, 5}) {
                     flav_qqbar.push_back({i, -i, 2});
                  }
                  // qqbar > glglbar (+g)
                  if (subprocess == "" || subprocess == "qqbar_glglbar") {
                     XSection_Tree tree(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixTree_uubar_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4),
                        flav_qqbar,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixVirt_uubar_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav_qqbar,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixSoft_uubar_glglbarg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav_qqbar,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uubar_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MRSSM::matrixTree_uubar_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixHard_uubar_glglbarg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC,
                        flav_qqbar,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "qqbar->glglbar(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  // gg > glglbar (+g)
                  if (subprocess == "" || subprocess == "gg_glglbar") {
                     const std::vector<std::array<int, 3>> flav {{21, 21, 1}};
                     XSection_Tree tree(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixTree_gg_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4),
                        flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixVirt_gg_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixSoft_gg_glglbarg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pgg, std::bind(&MRSSM::matrixTree_gg_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgg, std::bind(&MRSSM::matrixTree_gg_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m, m,
                        std::bind(&MRSSM::matrixHard_gg_glglbarg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC,
                        flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gg->glglbar(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  // gq > glglbar q and gqbar > glglbar qbar (the same ME by CP)
                  if (subprocess == "" || subprocess == "gq_glglbarq") {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 2, 3, 4, 5}) {
                        flav.push_back({21, i, 2});
                        flav.push_back({21, -i, 2});
                     }
                     XSection_SC sc(
                        parameters, m, m,
                        std::nullopt,
                        0., dC,
                        flav,
                        {{
                           // the gluon splits into the quark that enters qqbar > glglbar
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_uubar_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           // the quark emits the gluon that enters gg > glglbar
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_glglbar, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     // on-shell squarks (gq > sq glbar > gl glbar q) if heavier than the gluino
                     auto f =
                        mrssm_params.MassSq < mrssm_params.MassGlu
                           ? &MRSSM::matrixHard_gu_glglbaru
                              : (mrssm_params.WidthSq < 0 ? &MRSSM::matrixHard_gu_glglbaru_DR : &MRSSM::matrixHard_gu_glglbaru_DS);
                     XSection_HnonC hc(
                        parameters, m, m,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC,
                        flav,
                        hard_precision, hard_verbosity,
                        mrssm_squark_diagram_subtraction(mrssm, mrssm_params, {{2, &MRSSM::matrixHard_gu_glglbaru_DS_res35}, {3, &MRSSM::matrixHard_gu_glglbaru_DS_res45}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gq->glglbarq";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  break;
               }
               case Process::pp_sqgl_w_cc:
                  squark_gluino_nlo(mrssm, mrssm_params, SquarkGluinoMEs<MRSSM> {
                     &MRSSM::matrixTree_ug_suLglbar,
                     &MRSSM::matrixVirt_ug_suLglbar,
                     &MRSSM::matrixSoft_ug_suLglbarg_finite,
                     &MRSSM::matrixHard_ug_suLglbarg,
                     {&MRSSM::matrixHard_gg_suLglbarubar,
                      nullptr, &MRSSM::matrixHard_gg_suLglbarubar_DS, &MRSSM::matrixHard_gg_suLglbarubar_DS_res45,
                      nullptr, &MRSSM::matrixHard_gg_suLglbarubar_DSgl, &MRSSM::matrixHard_gg_suLglbarubar_DSgl_res35},
                     {&MRSSM::matrixHard_uubar_suLglbarubar,
                      &MRSSM::matrixHard_uubar_suLglbarubar_DR, &MRSSM::matrixHard_uubar_suLglbarubar_DS, &MRSSM::matrixHard_uubar_suLglbarubar_DS_res45,
                      &MRSSM::matrixHard_uubar_suLglbarubar_DRgl, &MRSSM::matrixHard_uubar_suLglbarubar_DSgl, &MRSSM::matrixHard_uubar_suLglbarubar_DSgl_res35},
                     {&MRSSM::matrixHard_ddbar_suLglbarubar,
                      &MRSSM::matrixHard_ddbar_suLglbarubar_DR, &MRSSM::matrixHard_ddbar_suLglbarubar_DS, &MRSSM::matrixHard_ddbar_suLglbarubar_DS_res45,
                      &MRSSM::matrixHard_ddbar_suLglbarubar_DRgl, &MRSSM::matrixHard_ddbar_suLglbarubar_DSgl, &MRSSM::matrixHard_ddbar_suLglbarubar_DSgl_res35},
                     {&MRSSM::matrixHard_uu_suLglbaru,
                      &MRSSM::matrixHard_uu_suLglbaru_DR, &MRSSM::matrixHard_uu_suLglbaru_DS, &MRSSM::matrixHard_uu_suLglbaru_DS_res45},
                     {&MRSSM::matrixHard_ud_suLglbard,
                      &MRSSM::matrixHard_ud_suLglbard_DR, &MRSSM::matrixHard_ud_suLglbard_DS, &MRSSM::matrixHard_ud_suLglbard_DS_res45},
                     {&MRSSM::matrixHard_udbar_suLglbardbar,
                      &MRSSM::matrixHard_udbar_suLglbardbar_DR, &MRSSM::matrixHard_udbar_suLglbardbar_DS, &MRSSM::matrixHard_udbar_suLglbardbar_DS_res45}});
                  break;
            } //channels
            break;
         } // MRSSM
         case Model::MSSM:
         {
            MSSM mssm(mssm_params);
            switch (channel) {
               case Process::pp_suLsuLdagger:
               {
                  /*
                  const double m1 = pt.get<double>("masses.squarks");
                  const double m2 = pt.get<double>("masses.squarks");
                  if (subprocess == "" || subprocess == "uubar_suLsuLdagger") {
                     std::vector<std::array<int, 3>> flav {{2, -2, 2}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MSSM::matrixTree_uubar_suLsuLdagger, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MSSM::matrixVirt_uubar_suLsuLdagger, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MSSM::matrixSoft_uubar_suLsuLdaggerg_finite, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MSSM::matrixTree_uubar_suLsuLdagger, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MSSM::matrixTree_uubar_suLsuLdagger, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MSSM::matrixHard_uubar_suLsuLdaggerg, mssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC,
                        flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "uubar->suLsuL*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  if (subprocess == "ddbar_suLsuLdagger" || subprocess == "") {
                     std::vector<std::array<int, 3>> flav {};
                     for (int i : {1, 3, 4, 5}) {
                        flav.push_back({i, -i, 2});
                     }
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MSSM::matrixTree_ddbar_suLsuLdagger, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MSSM::matrixVirt_ddbar_suLsuLdagger, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MSSM::matrixSoft_ddbar_suLsuLdaggerg_finite, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pqq, std::bind(&MSSM::matrixTree_ddbar_suLsuLdagger, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pqq, std::bind(&MSSM::matrixTree_ddbar_suLsuLdagger, mssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MSSM::matrixHard_ddbar_suLsuLdaggerg, mssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "ddbar->suLsuL*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  {
                     std::vector<std::array<int, 3>> flav {{21, 21, 1}};
                     XSection_Tree tree(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4), flav,
                        born_precision, born_verbosity
                     );
                     XSection_Virt virt(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixVirt_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7),
                        flav,
                        virt_precision, virt_verbosity
                     );
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixSoft_gg_suLsuLdaggerg_finite, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5),
                        dS, dC,
                        flav,
                        {{
                           {SplittingKernel::Pgg, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgg, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_gg_suLsuLdaggerg, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gg->suLsuL*(+g)";
                     if(enable_born) chan.b = tree.integrate();
                     if(enable_virt) chan.v = virt.integrate();
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  {
                     std::vector<std::array<int, 3>> flav {};
                     for( int el : { 1, -1, 3, -3, 4, -4, 5, -5}) flav.push_back({21, el, 2});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_ddbar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(&MRSSM::matrixHard_gd_suLsuLdaggerd, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity
                     );
                     ChannelResult chan;
                     chan.channel_name = "gq->suLsuL*q";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate();
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }

                  // g u > suL suLdagger
                  if( subprocess == "gu_suLsuLdaggeru" || subprocess == "" ) {
                     std::vector<std::array<int, 3>> flav {};
                     for( int el : { 2, -2 }) flav.push_back({21, el, 2});
                     XSection_SC sc(
                        parameters, m1, m2,
                        std::nullopt,
                        0., dC, flav,
                        {{
                           {SplittingKernel::Pqg, std::bind(&MRSSM::matrixTree_uubar_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)},
                           {SplittingKernel::Pgq, std::bind(&MRSSM::matrixTree_gg_suLsuLdagger, mrssm, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4)}
                        }},
                        sc_precision, sc_verbosity
                     );
                     auto f =
                        mrssm_params.MassGlu < mrssm_params.MassSq
                           ? &MRSSM::matrixHard_gu_suLsuLdaggeru
                              : (mrssm_params.WidthGlu < 0 ? &MRSSM::matrixHard_gu_suLsuLdaggeru_DR : &MRSSM::matrixHard_gu_suLsuLdaggeru_DS);
                     XSection_HnonC hc(
                        parameters, m1, m2,
                        std::bind(f, mrssm, std::placeholders::_1, std::placeholders::_2),
                        dS0, dC, flav,
                        hard_precision, hard_verbosity,
                        mrssm_diagram_subtraction(mrssm, mrssm_params, {{3, &MRSSM::matrixHard_gu_suLsuLdaggeru_DS_res45}})
                     );
                     ChannelResult chan;
                     chan.channel_name = "gu->suLsuL*u";
                     if(enable_sc) chan.s = sc.integrate();
                     if(enable_hard) chan.h = hc.integrate(chan.s);
                     print_to_terminal(chan);
                     allChannels.push_back(std::move(chan));
                  }
                  */
                  break;
               }
               case Process::pp_sqgl_w_cc:
                  squark_gluino_nlo(mssm, mssm_params, SquarkGluinoMEs<MSSM> {
                     &MSSM::matrixTree_ug_suLgl,
                     &MSSM::matrixVirt_ug_suLgl,
                     &MSSM::matrixSoft_ug_suLglg_finite,
                     &MSSM::matrixHard_ug_suLglg,
                     {&MSSM::matrixHard_gg_suLglubar,
                      nullptr, &MSSM::matrixHard_gg_suLglubar_DS, &MSSM::matrixHard_gg_suLglubar_DS_res45,
                      nullptr, &MSSM::matrixHard_gg_suLglubar_DSgl, &MSSM::matrixHard_gg_suLglubar_DSgl_res35},
                     {&MSSM::matrixHard_uubar_suLglubar,
                      &MSSM::matrixHard_uubar_suLglubar_DR, &MSSM::matrixHard_uubar_suLglubar_DS, &MSSM::matrixHard_uubar_suLglubar_DS_res45,
                      &MSSM::matrixHard_uubar_suLglubar_DRgl, &MSSM::matrixHard_uubar_suLglubar_DSgl, &MSSM::matrixHard_uubar_suLglubar_DSgl_res35},
                     {&MSSM::matrixHard_ddbar_suLglubar,
                      &MSSM::matrixHard_ddbar_suLglubar_DR, &MSSM::matrixHard_ddbar_suLglubar_DS, &MSSM::matrixHard_ddbar_suLglubar_DS_res45,
                      &MSSM::matrixHard_ddbar_suLglubar_DRgl, &MSSM::matrixHard_ddbar_suLglubar_DSgl, &MSSM::matrixHard_ddbar_suLglubar_DSgl_res35},
                     {&MSSM::matrixHard_uu_suLglu,
                      &MSSM::matrixHard_uu_suLglu_DR, &MSSM::matrixHard_uu_suLglu_DS, &MSSM::matrixHard_uu_suLglu_DS_res45},
                     {&MSSM::matrixHard_ud_suLgld,
                      &MSSM::matrixHard_ud_suLgld_DR, &MSSM::matrixHard_ud_suLgld_DS, &MSSM::matrixHard_ud_suLgld_DS_res45},
                     {&MSSM::matrixHard_udbar_suLgldbar,
                      &MSSM::matrixHard_udbar_suLgldbar_DR, &MSSM::matrixHard_udbar_suLgldbar_DS, &MSSM::matrixHard_udbar_suLgldbar_DS_res45}});
                  break;
               default:
                  console->error(
                     "Process {} isn't implemented in the MSSM at NLO",
                     pt.get<string>("process.process"));
                  return 1;
               } // channels
            break;
         } // MSSM
         case Model::Sgluons:
         {
            const Sgluons sgluons(sgluon_params);
            if (channel == Process::pp_OO) {
               sgluon_pair_nlo(sgluons, sgluon_params.mO, SgluonPairMEs<Sgluons> {
                  &Sgluons::matrixTree_uubar_OO, &Sgluons::matrixTree_gg_OO,
                  &Sgluons::matrixVirt_uubar_OO, &Sgluons::matrixVirt_gg_OO,
                  &Sgluons::matrixSoft_uubar_OOg_finite, &Sgluons::matrixSoft_gg_OOg_finite,
                  &Sgluons::matrixHard_uubar_OOg, &Sgluons::matrixHard_gg_OOg,
                  &Sgluons::matrixHard_gu_OOu, &Sgluons::matrixHard_gubar_OOubar});
            }
            break;
         }
      }
      j["technical parameters"] = {
         {"dS", dS},
         {"dC", dC},
         {"WidthOverMass", pt.get<double>("technical parameters.WidthOverMass")},
         {"eta_sign", eta_sign},
         {"delta", delta}
      };
      break;
   }
   }

   switch (order) {
      case Order::LO:
      {
         std::array<double, 3> tot_b {};
         for (ChannelResult const& ch : allChannels) {
            xsec_to_json(j, ch);
            tot_b += ch.b;
         }
         ChannelResult total{"total", tot_b, {}, {}, {}};
         print_to_terminal(total);
         break;
      }
      case Order::NLO:
      {
         std::array<double, 3> tot_b {};
         std::array<double, 3> tot_v {};
         std::array<double, 3> tot_s {};
         std::array<double, 3> tot_h {};
         for (ChannelResult const& ch : allChannels) {
            xsec_to_json(j, ch);
            tot_b += ch.b;
            tot_v += ch.v.value_or(std::array<double, 3>{0., 0., 0.});
            tot_s += ch.s.value_or(std::array<double, 3>{0., 0., 0.});
            tot_h += ch.h.value_or(std::array<double, 3>{0., 0., 0.});
         }
         ChannelResult total {"total", tot_b, tot_v, tot_s, tot_h};
         print_to_terminal(total);
         break;
      }
   }

   std::cout << std::endl;

   console->info("Elapsed {:.3}", sw);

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
   spdlog::get("console")->info("Calculation ended after {}", s.str());

   // write results to JSON file
   std::filesystem::path path(card);
   path.replace_extension();
   string json_outputfile_name =
      vm.count("json-outputfile-name")
         ? vm["json-outputfile-name"].as<string>()
         :  path.filename().string();
   int file_index = 0;
   std::string file_suffix = "";
   while (std::ifstream(json_outputfile_name + file_suffix + ".json")) {
      file_index += 1;
      file_suffix = "_" + std::to_string(file_index);
   }
   const std::string fileName = json_outputfile_name + file_suffix + ".json";
   std::ofstream o(fileName);
   o << std::setw(3) << j << std::endl;
   console->info("JSON output written to {}", fileName);
   o.close();

   return 0;
}

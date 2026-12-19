import math
import os
from os.path import relpath, dirname
import re
import sys
import importlib.machinery
import warnings
from docutils import nodes
from docutils.parsers.rst import Directive

from intersphinx_registry import get_intersphinx_mapping
import matplotlib
import matplotlib.pyplot as plt
from sphinx.util import inspect as sphinx_inspect
from sphinx.util import logging as sphinx_logging
from sphinx.ext.autosummary import Autosummary
from sphinx.ext.autosummary.generate import (
    generate_autosummary_docs,
    AutosummaryRenderer,
    find_autosummary_in_files,
    generate_autosummary_content,
)
from sphinx.util.osutil import ensuredir
from sphinx.ext.autosummary import (
    import_by_name,
    import_ivar_by_name,
    ImportExceptionGroup,
)
import importlib
import logging

import scipy
# Workaround for sphinx-doc/sphinx#6573
# ua._Function should not be treated as an attribute
import scipy._lib.uarray as ua
from scipy.special._ufunc_tools import _UFuncWrapper
from scipy.stats._distn_infrastructure import rv_generic
from scipy.stats._multivariate import multi_rv_generic
from pathlib import Path

# We will patch the generate_autosummary_docs function to ensure that stats
# inherited methods are not included in the autosummary stubs, but link to
# the parent class instead.
# See gh-XXXXX
original_generate_autosummary_docs = generate_autosummary_docs

old_isdesc = sphinx_inspect.isdescriptor
sphinx_inspect.isdescriptor = lambda obj: old_isdesc(obj) and not isinstance(
    obj, ua._Function
)
logger = sphinx_logging.getLogger(__name__)

# -----------------------------------------------------------------------------
# General configuration
# -----------------------------------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be extensions
# coming with Sphinx (named 'sphinx.ext.*') or your custom ones.

sys.path.insert(0, os.path.abspath(os.path.dirname(__file__)))

import numpydoc.docscrape as np_docscrape  # noqa: E402

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.coverage',
    'sphinx.ext.mathjax',
    'sphinx.ext.intersphinx',
    'numpydoc',
    'sphinx_copybutton',
    'sphinx_design',
    'scipyoptdoc',
    'doi_role',
    'matplotlib.sphinxext.plot_directive',
    'myst_nb',
    'jupyterlite_sphinx',
    'array_api_capabilities_table',
]


# Do some matplotlib config in case users have a matplotlibrc that will break
# things
matplotlib.use('agg')
plt.ioff()

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# The suffix of source filenames.
source_suffix = {'.rst': 'restructuredtext'}

# The main toctree document.
master_doc = 'index'

# General substitutions.
project = 'SciPy'
copyright = '2008, The SciPy community'

# The default replacements for |version| and |release|, also used in various
# other places throughout the built documents.
version = re.sub(r'\.dev.*$', r'.dev', scipy.__version__)
release = version

if os.environ.get('CIRCLE_JOB', False) and \
        os.environ.get('CIRCLE_BRANCH', '') != 'main':
    version = os.environ['CIRCLE_BRANCH']
    release = version

print(f"{project} (VERSION {version})")

# There are two options for replacing |today|: either, you set today to some
# non-false value, then it is used:
#today = ''
# Else, today_fmt is used as the format for a strftime call.
today_fmt = '%B %d, %Y'

# List of documents that shouldn't be included in the build.
#unused_docs = []

# The reST default role (used for this markup: `text`) to use for all documents.
default_role = "autolink"

# List of directories, relative to source directories, that shouldn't be searched
# for source files.
exclude_dirs = []
exclude_patterns = [  # glob-style
    "**.ipynb",
]

# If true, '()' will be appended to :func: etc. cross-reference text.
add_function_parentheses = False

# If true, the current module name will be prepended to all description
# unit titles (such as .. function::).
#add_module_names = True

# If true, sectionauthor and moduleauthor directives will be shown in the
# output. They are ignored by default.
# show_authors = False

# The name of the Pygments (syntax highlighting) style to use.
# pygments_style = 'sphinx'

# Ensure all our internal links work
nitpicky = True
nitpick_ignore = [
    # This ignores errors for classes (OptimizeResults, sparse.dok_array)
    # which inherit methods from `dict`. missing references to builtins get
    # ignored by default (see https://github.com/sphinx-doc/sphinx/pull/7254),
    # but that fix doesn't work for inherited methods.
    ("py:class", "a shallow copy of D"),
    ("py:class", "a set-like object providing a view on D's keys"),
    ("py:class", "a set-like object providing a view on D's items"),
    ("py:class", "an object providing a view on D's values"),
    ("py:class", "None.  Remove all items from D."),
    ("py:class", "(k, v), remove and return some (key, value) pair as a"),
    ("py:class", "None.  Update D from dict/iterable E and F."),
    ("py:class", "None.  Update D from mapping/iterable E and F."),
    ("py:class", "v, remove specified key and return the corresponding value."),
]

# be strict about warnings in our examples, we should write clean code
# (exceptions permitted for pedagogical purposes below)
warnings.resetwarnings()
warnings.filterwarnings('error')
# allow these and show them
warnings.filterwarnings('default', module='sphinx')  # internal warnings
# global weird ones that can be safely ignored
warnings.filterwarnings(  # matplotlib<->pyparsing issue
    'ignore', message="Exception creating Regex for oneOf.*",
    category=SyntaxWarning)
# warnings in examples (mostly) that we allow
# TODO: eventually these should be eliminated!
for key in (
        'invalid escape sequence',  # numpydoc 0.8 has some bad escape chars
        'The integral is probably divergent',  # stats.mielke example
        'underflow encountered in square',  # signal.filtfilt underflow
        'underflow encountered in multiply',  # scipy.spatial.HalfspaceIntersection
        'underflow encountered in nextafter',  # tuterial/interpolate.rst
        # stats.skewnorm, stats.norminvgauss, stats.gaussian_kde,
        # tutorial/stats.rst (twice):
        'underflow encountered in exp',
        ):
    warnings.filterwarnings(
        'once', message='.*' + key)
# docutils warnings when using notebooks (see gh-17322)
# these will hopefully be removed in the near future
for key in (
    r"The frontend.OptionParser class will be replaced",
    r"The frontend.Option class will be removed",
    ):
    warnings.filterwarnings('ignore', message=key, category=DeprecationWarning)
warnings.filterwarnings(
    'ignore',
    message=r'.*is obsoleted by Node.findall()',
    category=PendingDeprecationWarning,
)
warnings.filterwarnings(
    'ignore',
    message=r'There is no current event loop',
    category=DeprecationWarning,
)

# see: https://github.com/scipy/scipy/issues/22020
warnings.filterwarnings(
    'ignore',
    message=r'.*py:obj reference target not found: scipy.misc.*',
    category=Warning,
)
warnings.filterwarnings(
    'ignore',
    message=r'.*`scipy.stats.mstats` is deprecated.*',
    category=DeprecationWarning,
)

# See https://github.com/sphinx-doc/sphinx/issues/12589
suppress_warnings = [
    'autosummary.import_cycle',
]

# -----------------------------------------------------------------------------
# HTML output
# -----------------------------------------------------------------------------

html_theme = 'pydata_sphinx_theme'

html_logo = '_static/logo.svg'
html_favicon = '_static/favicon.ico'

html_sidebars = {
    "index": ["search-button-field"],
    "**": ["search-button-field", "sidebar-nav-bs"]
}
html_js_files = [('custom-icons.js', {"defer": "defer"}),]  # for custom header icon(s)
html_theme_options = {
    "header_links_before_dropdown": 7,
    "icon_links": [
      {
        "name": "GitHub",
        "url": "https://github.com/scipy/scipy",
        "icon": "fa-brands fa-github",
      },
      {
        "name": "Scientific Python Forum",
        "url": "https://discuss.scientific-python.org/c/contributor/scipy/",
        "icon": "fa-custom fa-SciPy_Forum", # defined in file `_static/custom-icons.js`
        "type": "fontawesome",
      },
    ],
    "logo": {
        "text": "SciPy",
    },
    "navbar_start": ["navbar-logo"],
    "navbar_end": ["version-switcher", "theme-switcher", "navbar-icon-links"],
    "navbar_persistent": [],
    "switcher": {
        "json_url": "https://scipy.github.io/devdocs/_static/version_switcher.json",
        "version_match": version,
    },
    "show_version_warning_banner": True,
    "secondary_sidebar_items": ["page-toc"],
    # The service https://plausible.io is used to gather simple
    # and privacy-friendly analytics for the site. The dashboard can be accessed
    # at https://analytics.scientific-python.org/docs.scipy.org
    # The Scientific-Python community is hosting and managing the account.
    "analytics": {
        "plausible_analytics_domain": "docs.scipy.org",
        "plausible_analytics_url": "https://views.scientific-python.org/js/script.js",
    },
}

if 'dev' in version:
    html_theme_options["switcher"]["version_match"] = "development"
    html_theme_options["show_version_warning_banner"] = False

# Used by `_templates/layout.html` to point readers of the contributor guide
# on released docs to the latest version. Check `scipy.__version__` rather
# than `version`, since the latter is overridden on CircleCI PR previews.
html_context = {"is_release_build": "dev" not in scipy.__version__}

html_title = f"{project} v{version} Manual"
html_static_path = ['_static']
html_last_updated_fmt = '%b %d, %Y'

html_css_files = [
    "scipy.css",
]

# html_additional_pages = {
#     'index': 'indexcontent.html',
# }
html_additional_pages = {}
html_use_modindex = True
html_domain_indices = False
html_copy_source = False
html_file_suffix = '.html'

htmlhelp_basename = 'scipy'

mathjax_path = "scipy-mathjax/MathJax.js?config=scipy-mathjax"

# sphinx-copybutton configurations
copybutton_prompt_text = r">>> |\.\.\. |\$ |In \[\d*\]: | {2,5}\.{3,}: | {5,8}: "
copybutton_prompt_is_regexp = True

# -----------------------------------------------------------------------------
# Intersphinx configuration
# -----------------------------------------------------------------------------
intersphinx_mapping = get_intersphinx_mapping(
    packages={"python", "numpy", "neps", "matplotlib", "asv", "statsmodels", "mpmath"}
)

# -----------------------------------------------------------------------------
# Numpy extensions
# -----------------------------------------------------------------------------

# If we want to do a phantom import from an XML file for all autodocs
phantom_import_file = 'dump.xml'

# Generate plots for example sections
numpydoc_use_plots = True
np_docscrape.ClassDoc.extra_public_methods = [  # should match class.rst
    '__call__', '__mul__', '__getitem__', '__len__', '__pow__', '__matmul__',
    '__truediv__', '__add__', '__rmul__', '__rmatmul__'
]

# -----------------------------------------------------------------------------
# Autosummary
# -----------------------------------------------------------------------------

autosummary_generate = True

# maps functions with a name same as a class name that is indistinguishable
# Ex: scipy.signal.czt and scipy.signal.CZT
# Otherwise, the stubs are overwritten when the name is same for
# OS (like MacOS) which has a filesystem that ignores the case
# See https://github.com/sphinx-doc/sphinx/pull/7927
autosummary_filename_map = {
    "scipy.signal.czt": "czt-function",
    "scipy.signal.ShortTimeFFT.t": "scipy.signal.ShortTimeFFT.t.lower",
    "scipy.stats.logistic": "scipy.stats.logistic.lower",
    "scipy.stats.uniform": "scipy.stats.uniform.lower",
}


# -----------------------------------------------------------------------------
# Autodoc
# -----------------------------------------------------------------------------

autodoc_default_options = {
    'inherited-members': None,
}
autodoc_typehints = 'none'


# -----------------------------------------------------------------------------
# Coverage checker
# -----------------------------------------------------------------------------
coverage_ignore_modules = r"""
    """.split()
coverage_ignore_functions = r"""
    test($|_) (some|all)true bitwise_not cumproduct pkgload
    generic\.
    """.split()
coverage_ignore_classes = r"""
    """.split()

coverage_c_path = []
coverage_c_regexes = {}
coverage_ignore_c_items = {}


#------------------------------------------------------------------------------
# Matplotlib plot_directive options
#------------------------------------------------------------------------------

plot_pre_code = """
import warnings
for key in (
        '`kurtosistest` p-value may be',  # intentionally "bad" example in docstring
        'pade',
        'lagrange',
        'approximate_taylor_polynomial',
        'tsearch',
        'minkowski_distance_p',
        'minkowski_distance',
        'distance_matrix',
        'mathieu_cem',
        'mathieu_sem',
        ):
    warnings.filterwarnings(action='ignore', message='.*' + key + '.*')

import numpy as np
np.random.seed(123)
"""

plot_include_source = True
plot_formats = [('png', 96)]
plot_html_show_formats = False
plot_html_show_source_link = False

phi = (math.sqrt(5) + 1)/2

font_size = 13*72/96.0  # 13 px

plot_rcparams = {
    'font.size': font_size,
    'axes.titlesize': font_size,
    'axes.labelsize': font_size,
    'xtick.labelsize': font_size,
    'ytick.labelsize': font_size,
    'legend.fontsize': font_size,
    'figure.figsize': (3*phi, 3),
    'figure.subplot.bottom': 0.2,
    'figure.subplot.left': 0.2,
    'figure.subplot.right': 0.9,
    'figure.subplot.top': 0.85,
    'figure.subplot.wspace': 0.4,
    'text.usetex': False,
}

# -----------------------------------------------------------------------------
# Notebook tutorials with MyST-NB and JupyterLite
# -----------------------------------------------------------------------------

# 1. MyST-NB configuration
nb_execution_mode = "cache"
# Ignore notebooks generated by jupyterlite-sphinx for interactive examples.
nb_execution_excludepatterns = ["_contents/*.ipynb"]
# Prevent creation of transition syntax when adding footnotes
# See https://github.com/executablebooks/MyST-Parser/issues/352
myst_footnote_transition = False
myst_enable_extensions = [
    "colon_fence",
    "dollarmath",
    "substitution",
    "linkify",
]
nb_render_markdown_format = "myst"
render_markdown_format = "myst"
# Fix rendering of MathJax objects in Jupyter notebooks
myst_update_mathjax = False

# 2. jupyterlite-sphinx configuration

# Strip out cells tagged with "jupyterlite_sphinx_strip" from the
# interactive renditions of the notebooks
strip_tagged_cells = True

# Enable overrides for JupyterLite settings at runtime
jupyterlite_overrides = "overrides.json"

#------------------------------------------------------------------------------
# Interactive examples with jupyterlite-sphinx
#------------------------------------------------------------------------------
global_enable_try_examples = True
try_examples_global_button_text = "Try it in your browser!"
try_examples_global_warning_text = (
    "SciPy's interactive examples with Jupyterlite are experimental and may"
    " not always work as expected. Execution of cells containing imports may"
    " result in large downloads (up to 60MB of content for the first import"
    " from SciPy). Load times when importing from SciPy may take roughly 10-20"
    " seconds. If you notice any problems, feel free to open an"
    " [issue](https://github.com/scipy/scipy/issues/new/choose)."
)

# -----------------------------------------------------------------------------
# Source code links
# -----------------------------------------------------------------------------

# Not the same as from sphinx.util import inspect and needed here
import inspect  # noqa: E402

for name in ['sphinx.ext.linkcode', 'linkcode', 'numpydoc.linkcode']:
    try:
        __import__(name)
        extensions.append(name)
        break
    except ImportError:
        pass
else:
    print("NOTE: linkcode extension not found -- no links to source generated")


def linkcode_resolve(domain, info):
    """
    Determine the URL corresponding to Python object
    """
    if domain != 'py':
        return None

    modname = info['module']
    fullname = info['fullname']

    submod = sys.modules.get(modname)
    if submod is None:
        return None

    obj = submod
    for part in fullname.split('.'):
        try:
            obj = getattr(obj, part)
        except Exception:
            return None

    # Use the original function object if it is wrapped.
    while hasattr(obj, "__wrapped__"):
        obj = obj.__wrapped__
    # SciPy's distributions are instances of *_gen. Point to this
    # class since it contains the implementation of all the methods.
    if isinstance(obj, rv_generic | multi_rv_generic):
        obj = obj.__class__
    # Much like ufuncs, ufunc_wrappers have no source location.
    if isinstance(obj, _UFuncWrapper):
        return None
    try:
        fn = inspect.getsourcefile(obj)
    except Exception:
        fn = None
    if not fn:
        try:
            fn = inspect.getsourcefile(sys.modules[obj.__module__])
        except Exception:
            fn = None
    if not fn:
        return None

    try:
        source, lineno = inspect.getsourcelines(obj)
    except Exception:
        lineno = None

    if lineno:
        linespec = f"#L{lineno}-L{lineno + len(source) - 1}"
    else:
        linespec = ""

    startdir = os.path.abspath(os.path.join(dirname(scipy.__file__), '..'))
    fn = relpath(fn, start=startdir).replace(os.path.sep, '/')

    if fn.startswith('scipy/'):
        m = re.match(r'^.*dev0\+([a-f0-9]+)$', scipy.__version__)
        base_url = "https://github.com/scipy/scipy/blob"
        if m:
            return f"{base_url}/{m.group(1)}/{fn}{linespec}"
        elif 'dev' in scipy.__version__:
            return f"{base_url}/main/{fn}{linespec}"
        else:
            return f"{base_url}/v{scipy.__version__}/{fn}{linespec}"
    else:
        return None


# Strip seeds from the rendered examples so that readers do not copy them.
# numpydoc connects its own ``autodoc-process-docstring`` handler at the default
# priority (500), so connecting at a higher priority (see ``setup`` below) runs
# after it and rewrites the RST that numpydoc rendered, including the ``.. plot::``
# block that ``numpydoc_use_plots`` adds.
# Hexadecimal or decimal seed, case-insensitive.
_RNG_SEED_RE = re.compile(r"np\.random\.default_rng\((0x[0-9A-F]+|\d+)\)", re.I)


def _strip_rng_seeds(app, what, name, obj, options, lines):
    lines[:] = [_RNG_SEED_RE.sub("np.random.default_rng()", line) for line in lines]


class LegacyDirective(Directive):
    """
    Adapted from docutils/parsers/rst/directives/admonitions.py

    Uses a default text if the directive does not have contents. If it does,
    the default text is concatenated to the contents.

    """
    has_content = True
    node_class = nodes.admonition
    optional_arguments = 1

    def run(self):
        try:
            obj = self.arguments[0]
        except IndexError:
            # Argument is empty; use default text
            obj = "submodule"
        text = (f"This {obj} is considered legacy and will no longer receive "
                "updates. While we currently have no plans to remove it, "
                "we recommend that new code uses more modern alternatives instead."
        )

        try:
            self.content[0] = text+" "+self.content[0]
        except IndexError:
            # Content is empty; use the default text
            source, lineno = self.state_machine.get_source_and_line(
                self.lineno
            )
            self.content.append(
                text,
                source=source,
                offset=lineno
            )
        text = '\n'.join(self.content)
        # Create the admonition node, to be populated by `nested_parse`
        admonition_node = self.node_class(rawsource=text)
        # Set custom title
        title_text = "Legacy"
        textnodes, _ = self.state.inline_text(title_text, self.lineno)
        title = nodes.title(title_text, '', *textnodes)
        # Set up admonition node
        admonition_node += title
        # Select custom class for CSS styling
        admonition_node['classes'] = ['admonition-legacy']
        # Parse the directive contents
        self.state.nested_parse(self.content, self.content_offset,
                                admonition_node)
        return [admonition_node]


_EXT_SUFFIXES = tuple(importlib.machinery.EXTENSION_SUFFIXES)


def _extension_origin(mod):
    origin = getattr(getattr(mod, "__spec__", None), "origin", "") or ""
    return origin if origin.endswith(_EXT_SUFFIXES) else ""


def _note_extension_dependency(app, what, name, obj, options, lines):
    """Rebuild pages when the extension module holding the docstring changes.

    Sphinx records the Python source of the module an object is documented from,
    and only falls back to the compiled module when that has no source at all. So
    for anything re-exported into a pure-Python package -- ``scipy.special``
    re-exporting ``loggamma`` from ``_special_ufuncs*.so``, say -- it records
    ``scipy/special/__init__.py``, and rebuilding the extension never invalidates
    the page. See gh-23440.
    """
    # an object that knows its own module is authoritative; scanning past it
    # matches any extension that merely imports the object (gh-23440 review).
    # This branch is redundant once sphinx-doc/sphinx#14594 is our minimum; the
    # fallback below is not, as Sphinx cannot attribute a __module__-less object.
    if modname := getattr(obj, "__module__", None):
        if origin := _extension_origin(sys.modules.get(modname)):
            app.env.note_dependency(origin)
        return
    # ufuncs carry no __module__, so fall back to locating the providing submodule
    parent, _, attr = name.rpartition(".")
    if not parent:
        return
    # an alias is exposed under a name the submodule does not know it by (digamma/psi)
    attrs = {attr, getattr(obj, "__name__", "")} - {""}
    prefix = parent + "."
    for sub_name, sub in list(sys.modules.items()):
        if sub_name.startswith(prefix) and any(
            getattr(sub, a, None) is obj for a in attrs
        ):
            if origin := _extension_origin(sub):
                app.env.note_dependency(origin)
                return


class InheritanceAwareAutosummary(Autosummary):
    """Custom autosummary that links inherited methods to parent class
    documentation.

    Used in `scipy.stats`.
    """

    def get_table(self, items):
        """Override to modify the autosummary table."""
        new_items = []
        for name, signature, summary, orig_name in items:
            real_name = orig_name
            newdist = importlib.import_module(
                "scipy.stats._univariate_distribution._distributions"
            )
            try:
                # Extract the class and method name
                module_name, class_name, obj_name = self._parse_name(orig_name)
                if class_name in newdist.__all__:
                    if module_name and class_name and obj_name:
                        module = __import__(module_name, fromlist=[class_name])
                        cls = getattr(module, class_name)
                        # Find where the method is actually defined
                        # Skip the first class (self)
                        for parent in inspect.getmro(cls)[1:]:
                            if obj_name in parent.__dict__:
                                # Found in parent, change target to parent's method
                                real_name = (
                                    f"{parent.__module__}.{parent.__name__}.{obj_name}"
                                )
                                break
            except (ImportError, AttributeError, ValueError):
                # If anything goes wrong, keep the original target
                pass

            new_items.append((name, signature, summary, real_name))

        return super().get_table(new_items)

    def _parse_name(self, name):
        """Helper to parse a fully qualified method name."""
        parts = name.split(".")
        if len(parts) >= 3:
            module_name = ".".join(parts[:-2])
            class_name = parts[-2]
            method_name = parts[-1]
            return module_name, class_name, method_name
        return None, None, None


def custom_generate_autosummary_docs(
    sources,
    output_dir=None,
    suffix=".rst",
    base_path=None,
    imported_members=False,
    app=None,
    overwrite=True,
    encoding="utf-8",
    removed=[],  # noqa: B006
):
    """Generate autosummary documentation for the given sources.

    Custom version of `sphinx.ext.autosummary.generate.generate_autosummary_docs`
    that handles the case of inherited methods in `scipy.stats`.
    """
    assert app is not None, "app is required"

    showed_sources = sorted(sources)
    if len(showed_sources) > 20:
        showed_sources = showed_sources[:10] + ["..."] + showed_sources[-10:]
    logger.info(
        "[autosummary] generating autosummary for: %s", ", ".join(showed_sources)
    )

    if output_dir:
        logger.info("[autosummary] writing to %s", output_dir)

    if base_path is not None:
        base_path = Path(base_path)
        source_paths = [base_path / filename for filename in sources]
    else:
        source_paths = list(map(Path, sources))

    template = AutosummaryRenderer(app)

    # read
    items = find_autosummary_in_files(source_paths)

    # keep track of new files
    new_files: list[Path] = []
    all_files: list[Path] = []

    filename_map = app.config.autosummary_filename_map

    # write
    for entry in sorted(set(items), key=str):
        if entry.path is None:
            # The corresponding autosummary:: directive did not have
            # a :toctree: option
            continue

        path = output_dir or os.path.abspath(entry.path)
        ensuredir(path)

        try:
            name, obj, parent, modname = import_by_name(entry.name)
            qualname = name.replace(modname + ".", "")
        except ImportExceptionGroup as exc:
            try:
                # try to import as an instance attribute
                name, obj, parent, modname = import_ivar_by_name(entry.name)
                qualname = name.replace(modname + ".", "")
            except ImportError as exc2:
                if exc2.__cause__:
                    exceptions: list[BaseException] = [*exc.exceptions, exc2.__cause__]
                else:
                    exceptions = [*exc.exceptions, exc2]

                errors = list({f"* {type(e).__name__}: {e}" for e in exceptions})
                logger.warning(
                    "[autosummary] failed to import %s.\nPossible hints:\n%s",
                    entry.name,
                    "\n".join(errors),
                )
                continue

        # Custom autosummary for scipy.stats
        newdist = importlib.import_module(
            "scipy.stats._univariate_distribution._distributions"
        )
        inherited = False
        if inspect.isfunction(obj) or isinstance(obj, property):
            if qualname.split(".")[0] in newdist.__all__:
                if inspect.isfunction(obj):
                    if obj.__qualname__ != qualname:
                        # This is an inherited object; do not generate a stub
                        # file for it
                        inherited = True
                        app.config.autosummary_filename_map[f"{name}"] = (
                            f"{obj.__module__}.{obj.__qualname__}"
                        )
                elif isinstance(obj, property):
                    # Check if the property is inherited from a parent class
                    # Distribution-specific properties are defined by
                    # ._update_parameters, and their qualname is
                    # ._update_parameters.<locals>.<lambda>
                    if (
                        obj.fget.__qualname__ != qualname
                        and obj.fget.__name__ == qualname.split(".")[-1]
                    ):
                        # This is an inherited property; do not generate a stub
                        # file for it
                        inherited = True
                        app.config.autosummary_filename_map[f"{name}"] = (
                            f"{obj.fget.__module__}.{obj.fget.__qualname__}"
                        )

        if inherited:
            # The parent class page generates this stub with the right
            # automethod target; writing it here would produce a stub
            # pointing at the subclass instead.
            continue

        filename_map = app.config.autosummary_filename_map

        context: dict = {**app.config.autosummary_context}

        content = generate_autosummary_content(
            name,
            obj,
            parent,
            template,
            entry.template,
            imported_members,
            entry.recursive,
            context,
            modname,
            qualname,
            config=app.config,
            events=app.events,
            registry=app.registry,
        )

        file_path = Path(path, filename_map.get(name, name) + suffix)
        all_files.append(file_path)
        if file_path.is_file():
            with file_path.open(encoding=encoding) as f:
                old_content = f.read()

            if content == old_content:
                continue
            if overwrite:  # content has changed
                with file_path.open("w", encoding=encoding) as f:
                    f.write(content)
                new_files.append(file_path)
        else:
            with open(file_path, "w", encoding=encoding) as f:
                f.write(content)
            new_files.append(file_path)

    # descend recursively to new files
    if new_files:
        all_files.extend(
            custom_generate_autosummary_docs(
                [str(f) for f in new_files],
                output_dir=output_dir,
                suffix=suffix,
                base_path=base_path,
                imported_members=imported_members,
                app=app,
                overwrite=overwrite,
            )
        )

    return all_files


class InfoFilter(logging.Filter):
    """Filter 'document is referenced in multiple toctrees' messages."""

    def __init__(self, app):
        self.app = app
        super().__init__()

    def filter(self, record: logging.LogRecord) -> bool:
        msg = record.getMessage()
        filter_out = "document is referenced in multiple toctrees"
        return filter_out not in msg


def setup(app):
    app.add_directive("legacy", LegacyDirective)
    app.connect("autodoc-process-docstring", _note_extension_dependency)
    app.connect("autodoc-process-docstring", _strip_rng_seeds, priority=600)
    app.add_directive("autosummary", InheritanceAwareAutosummary, override=True)

    # Patch the generate_autosummary_docs function to ensure inherited methods
    # are not included in the autosummary stubs (link to parent class instead)
    import sphinx.ext.autosummary.generate

    sphinx.ext.autosummary.generate.generate_autosummary_docs = (
        custom_generate_autosummary_docs
    )

    logger = logging.getLogger("sphinx")
    info_handler, *_ = [
        h for h in logger.handlers if isinstance(h, logging.StreamHandler)
    ]
    info_handler.addFilter(InfoFilter(app))
    logger.addHandler(info_handler)

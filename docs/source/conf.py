# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

import datetime
import os
import subprocess
import sys
from pathlib import Path
from zoneinfo import ZoneInfo

import setuptools_scm

sys.path.insert(0, os.path.abspath('../../'))  # 指向pygrt模块的根目录

html_last_updated_fmt = '%Y-%m-%d'


def setup(app):
    app.add_css_file('my_theme.css')
    app.connect('config-inited', set_author_info)
    app.connect('env-updated', collect_page_dates)
    app.connect('html-page-context', set_page_dates)


def set_author_info(app, config):
    config.author = 'Zhu Dengda' if config.language == 'en' else '朱邓达'
    config.copyright = f"2024-{datetime.date.today().year}, {config.author}"


def get_creation_date(path):
    # 只读取文件头的元数据，忽略正文和示例中的 :date:
    with path.open(encoding='utf-8-sig') as source:
        for line in source:
            if line.startswith(':date:'):
                return line.removeprefix(':date:').strip()
            if line.strip() and not line.startswith(':'):
                break
    return None


def get_update_dates(source):
    # 一次查询当前版本的中文文档历史，每个文件首次出现的提交即为最近一次修改
    cmd = ['git', '-c', 'core.quotePath=false', 'log', '--relative', '--no-renames', '--no-show-signature',
           '--format=%at', '--name-only', '--', '*.rst']
    try:
        history = subprocess.check_output(cmd, cwd=source, encoding='utf-8', stderr=subprocess.PIPE)
    except (OSError, subprocess.CalledProcessError):
        return {}

    dates = {}
    timezone = ZoneInfo('Asia/Shanghai')
    for line in history.splitlines():
        if line.isdecimal():
            updated = datetime.datetime.fromtimestamp(int(line), timezone).strftime(html_last_updated_fmt)
        elif line.endswith('.rst'):
            dates.setdefault(line, updated)
    return dates


def collect_page_dates(app, env):
    # 中英文构建均使用 docs/source 下的配置，英文源目录可能是临时软链接目录
    source = Path(app.confdir)
    updates = get_update_dates(source)
    previous = getattr(env, 'page_dates', {})
    env.page_dates = {}
    for name in env.found_docs:
        relative = Path(env.doc2path(name, False))
        if relative.suffix != '.rst' or not (source / relative).is_file():
            continue
        created = get_creation_date(source / relative)
        if created:
            env.page_dates[name] = (created, updates.get(relative.as_posix(), created))

    # 中文日期变化时，即使英文译文未改动，也要重新输出对应的 HTML
    return [name for name in env.found_docs if previous.get(name) != env.page_dates.get(name)]


def set_page_dates(app, pagename, templatename, context, doctree):
    context['created'], context['last_updated'] = app.env.page_dates.get(pagename, (None, None))


# 获取全局最新时间函数
def get_global_last_updated():
    try:
        cmd = ['git', 'log', '-1', '--format=%ad', f'--date=format:{html_last_updated_fmt}', '--all', '--', '.']
        result = subprocess.run(cmd, capture_output=True, text=True)
        return result.stdout.strip() if result.returncode == 0 else None
    except:
        return None

project = 'PyGRT'
# 引入版本信息
version = setuptools_scm.get_version(root='../..', relative_to=__file__)
release = version

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

sys.path.append(os.path.abspath("_extensions"))
extensions = [
    "sphinx.ext.napoleon",
    "sphinx.ext.autodoc",
    'sphinx.ext.viewcode',
    "recommonmark",
    "sphinx_markdown_tables",
    "sphinx_copybutton",
    "sphinx.ext.intersphinx",
    "breathe",
    'sphinx.ext.mathjax',
    "nbsphinx",
    'sphinx_tabs.tabs',
    'sphinxcontrib.mermaid',
    'sphinx.ext.imgconverter',
    'sphinx_design',
    'sphinx_jinja',
    "gmtplot",
] 

sphinx_tabs_valid_builders = ['linkcheck']
sphinx_tabs_disable_tab_closing = True   # 选项卡不关闭

nbsphinx_allow_errors = True  # 在构建文档时允许 Notebook 中的错误
nbsphinx_execute = 'never'   # 不执行 Notebook，只是展示内容
nbsphinx_requirejs_path = ''  # 加上该选项，否则nbsphinx插件会导致mermaid无法使用zoom

# 使用mermaid绘制简易流程图
# mermaid_output_format = 'raw'
# mermaid_version = 'latest'  
# mermaid_d3_zoom = True

source_suffix = {
    '.rst': 'restructuredtext',
    # '.txt': 'markdown',
    '.md': 'markdown',
} 

myst_enable_extensions = [
    "tasklist",
    "deflist",
    "dollarmath",
]

# Breathe configuration
breathe_projects = {
    "h_PyGRT": "../doxygen_h/xml",
}
breathe_default_project = "h_PyGRT"
breathe_domain_by_extension = {
    'h': 'c',  # 将所有.h文件视为C语言
    'c': 'c',
}
breathe_default_domain = 'c'  # 或者明确设置默认域

templates_path = ['_templates']
exclude_patterns = []

language = 'zh_CN'
# locale_dirs = ['../locales/']  # 存放翻译文件的目录
# gettext_uuid = False
# gettext_compact = False

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

# html_theme = 'alabaster'
master_doc = 'index'  
html_theme = 'sphinx_rtd_theme'
html_theme_options = {
    'analytics_anonymize_ip': False,
    'logo_only': False,  # True
    'version_selector': True,
    'language_selector': True,
    'prev_next_buttons_location': 'bottom',
    'style_external_links': False,
    'collapse_navigation': True,
    'sticky_navigation': False, #True,
    'navigation_depth': 4,
    'includehidden': True,
    'titles_only': False,
}

html_logo = "../../figs/logo_transparent.png"
html_show_sourcelink = False
html_static_path = ['_static']
# 将域名验证文件复制到 HTML 输出目录，并保留 .well-known 路径
html_extra_path = ['_extra']
html_css_files = ['my_theme.css']
html_js_files = [
    'my_custom.js',
]

html_context = {
    'global_last_updated': get_global_last_updated(),
    'master_doc': 'index'
}

autodoc_default_options = {
    'member-order': 'bysource',
    'special-members': '__init__',
}


intersphinx_mapping = {
    'obspy': ('https://docs.obspy.org/', None),
    'numpy': ('https://numpy.org/doc/stable/', None)
}

def get_version_from_file():
    with open("../../pygrt/C_extension/version", "r") as f:
        return f.readline()

# 别名
rst_epilog = f"""
.. |Stream| replace:: :class:`~obspy.core.stream.Stream`
.. |Trace| replace:: :class:`~obspy.core.trace.Trace`
.. |GRT_VERSION| replace:: {get_version_from_file()}
.. |sCoulomb| replace:: :ref:`sCoulomb <finite-fault-file>`
.. |aki2009| replace:: :ref:`Aki and Richards, 2009 <reference>`
.. |aki2009p| replace:: :ref:`Aki and Richards (2009) <reference>`
.. |bouchon1981| replace:: :ref:`Bouchon, 1981 <reference>`
.. |bouchon1981p| replace:: :ref:`Bouchon (1981) <reference>`
.. |ji1995| replace:: :ref:`纪晨和姚振兴, 1995 <reference>`
.. |ji1995p| replace:: :ref:`纪晨和姚振兴 (1995) <reference>`
.. |xie1989| replace:: :ref:`谢小碧和姚振兴, 1989 <reference>`
.. |xie1989p| replace:: :ref:`谢小碧和姚振兴 (1989) <reference>`
.. |yao2026| replace:: :ref:`姚振兴和谢小碧, 2026 <reference>`
.. |yao2026p| replace:: :ref:`姚振兴和谢小碧 (2026) <reference>`
.. |yao1983| replace:: :ref:`Yao and Harkrider, 1983 <reference>`
.. |yao1983p| replace:: :ref:`Yao and Harkrider (1983) <reference>`
.. |zhang2021| replace:: :ref:`张海明, 2021 <reference>`
.. |zhang2021p| replace:: :ref:`张海明 (2021) <reference>`
.. |chen2001| replace:: :ref:`Chen and Zhang, 2001 <reference>`
.. |chen2001p| replace:: :ref:`Chen and Zhang (2001) <reference>`
.. |zhang2024| replace:: :ref:`张海明和冯禧, 2024 <reference>`
.. |zhang2024p| replace:: :ref:`张海明和冯禧 (2024) <reference>`
.. |zhang2003| replace:: :ref:`Zhang et al., 2003 <reference>`
.. |zhang2003p| replace:: :ref:`Zhang et al. (2003) <reference>`
.. |kennett1979| replace:: :ref:`Kennett and Kerry, 1979 <reference>`
.. |kennett1979p| replace:: :ref:`Kennett and Kerry (1979) <reference>`
.. |pygrt2025| replace:: :ref:`Zhu et al., 2025a <reference>`
.. |pygrt2025p| replace:: :ref:`Zhu et al. (2025a) <reference>`
.. |dcm2025| replace:: :ref:`Zhu et al., 2025b <reference>`
.. |dcm2025p| replace:: :ref:`Zhu et al. (2025b) <reference>`
.. |ars2026| replace:: :ref:`Zhu et al., 2026 <reference>`
.. |ars2026p| replace:: :ref:`Zhu et al. (2026) <reference>`
.. |buchen1996| replace:: :ref:`Buchen and Ben-Hador, 1996 <reference>`
.. |buchen1996p| replace:: :ref:`Buchen and Ben-Hador (1996) <reference>`
.. |hisada1995| replace:: :ref:`Hisada, 1995 <reference>`
.. |hisada1995p| replace:: :ref:`Hisada (1995) <reference>`

.. |NetCDF| replace:: `NetCDF <https://zh.wikipedia.org/wiki/NetCDF>`__
.. |FFTW| replace:: `FFTW <https://www.fftw.org/>`__
.. |GMT| replace:: `GMT <https://gmt-china.org/>`__
.. |Matplotlib| replace:: `Matplotlib <https://matplotlib.org/>`__
"""

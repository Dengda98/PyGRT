"""使用已准备好的示例和 API 文档，构建 PyGRT 的 HTML 页面"""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager


DOCS = Path(__file__).resolve().parent
SOURCE = DOCS / "source"
ENGLISH = DOCS / "source_en"
LANGUAGES = {"zh-cn": "zh_CN", "en": "en"}


@contextmanager
def source_directory(language):
    """英文临时目录与 source 同级，保留文档中的相对路径"""
    if language == "en":
        with tempfile.TemporaryDirectory(prefix=".source-en-", dir=DOCS) as temporary:
            yield Path(temporary)
    else:
        yield SOURCE


def link_english_source(destination):
    """在空目录中组合英文译文和共享资源"""
    if not (ENGLISH / "index.rst").is_file():
        raise FileNotFoundError("Missing English homepage: docs/source_en/index.rst")

    def link_source(src, dst):
        # 链接到实际文件，避免复制示例数据，并保留 Git 追踪的源文件路径
        path = Path(src)
        relative = path.relative_to(SOURCE)
        if path.suffix in {".rst", ".rst_"} and relative.parts[0] != "API":
            translation = ENGLISH / relative
            if translation.is_file():
                path = translation
        Path(dst).symlink_to(path)

    shutil.copytree(SOURCE, destination, dirs_exist_ok=True, copy_function=link_source,
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))


def render(language, source, output, *, fresh=True):
    if language == "en":
        link_english_source(source)

    alternate_language = "en" if language == "zh-cn" else "zh-cn"
    # gmtplot 在 doctrees 的上级目录生成图片，两种语言并行构建时需要各自独立
    doctrees = DOCS / "build" / language / "doctrees"
    env = os.environ.copy()
    env["PATH"] = str(DOCS.parent / "pygrt/C_extension/bin") + os.pathsep + env["PATH"]
    subprocess.run([
        sys.executable, "-m", "sphinx", "-T", *(["-E"] if fresh else []), "-b", "html",
        "-c", str(SOURCE), "-d", str(doctrees),
        "-D", f"language={LANGUAGES[language]}", "-A", f"alternate_language={alternate_language}",
        str(source), str(output / language),
    ], env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=[*LANGUAGES, "index"])
    target = parser.parse_args().target
    output = Path(os.environ.get("READTHEDOCS_OUTPUT", DOCS / "build")).resolve() / "html"

    if target == "index":
        # 在版本根目录保留域名验证文件和静态入口
        shutil.copytree(SOURCE / "_extra", output, dirs_exist_ok=True)
        (output / "index.html").write_text(
            '<!doctype html>\n<meta charset="utf-8">\n<title>PyGRT</title>\n'
            '<h1>PyGRT</h1>\n<a href="zh-cn/">中文</a> | <a href="en/">English</a>\n',
            encoding="utf-8",
        )
    else:
        with source_directory(target) as source:
            render(target, source, output)


if __name__ == "__main__":
    main()

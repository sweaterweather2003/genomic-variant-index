import asyncio
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from fastapi import HTTPException
from fastapi.responses import FileResponse

from web.app import benchmark_figure


class BenchmarkFigureTests(unittest.TestCase):
    def test_serves_an_allowed_png(self):
        filename = "1_latency_by_query.png"
        with TemporaryDirectory() as directory:
            path = Path(directory) / filename
            path.write_bytes(b"\x89PNG\r\n\x1a\n")
            with patch("web.app.FIGURES_PATH", Path(directory)):
                response = asyncio.run(benchmark_figure(filename))

        self.assertIsInstance(response, FileResponse)
        self.assertEqual(response.media_type, "image/png")
        self.assertEqual(Path(response.path).name, filename)

    def test_rejects_unknown_chart_names(self):
        with self.assertRaises(HTTPException) as error:
            asyncio.run(benchmark_figure("unknown.png"))

        self.assertEqual(error.exception.status_code, 404)

    def test_reports_missing_generated_chart(self):
        with TemporaryDirectory() as directory:
            with patch("web.app.FIGURES_PATH", Path(directory)):
                with self.assertRaises(HTTPException) as error:
                    asyncio.run(benchmark_figure("1_latency_by_query.png"))

        self.assertEqual(error.exception.status_code, 503)


if __name__ == "__main__":
    unittest.main()
